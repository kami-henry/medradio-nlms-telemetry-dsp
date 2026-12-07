(function () {
  'use strict';

  var NLMS_TAPS = 64;
  var NLMS_EPS = 1e-6;
  var HOP_PAIR_A = 418.08125;
  var HOP_PAIR_B = 418.1375;

  var state = {
    running: false,
    freqMhz: HOP_PAIR_A,
    jammedFreqMhz: null,
    ccaThreshDbm: -85,
    autoHop: true,
    nlmsEnabled: true,
    audioMonitor: false,
    mu: 0.030,
    tissueDepthMm: 35,
    hopCount: 0,
    lastHopMs: 0,
    rmsDbm: -104.0,
    preSnrDb: 18.0,
    postSnrDb: 18.0,
    nlmsGainDb: 0.0,
    tissueAttenDb: 7.50
  };

  var audio = {
    ctx: null,
    desiredOsc: null,
    desiredGain: null,
    interfOsc: null,
    interfGain: null,
    noiseNode: null,
    noiseGain: null,
    merger: null,
    nlmsProc: null,
    analyser: null,
    monitorGain: null,
    timeBuf: null
  };

  var weights = new Float32Array(NLMS_TAPS);
  var xHist = new Float32Array(NLMS_TAPS);
  var scopeRaw = new Float32Array(256);
  var scopeClean = new Float32Array(256);
  var ccaTimer = null;

  function byId(id) {
    return document.getElementById(id);
  }

  function clamp(val, min, max) {
    return Math.max(min, Math.min(max, val));
  }

  // Calibrated to Gabriel (1996) Cole-Cole muscle model at 413-453 MHz
  function computeTissueAttenDb(freqMhz, depthMm) {
    var alphaDbPerMm = 0.1227 * Math.pow(freqMhz / 418.08125, 0.23);
    return 3.2 + (alphaDbPerMm * depthMm);
  }

  function formatFreq(f) {
    return f.toFixed(5).replace(/0+$/, '').replace(/\.$/, '') + ' MHz';
  }

  function addLog(msg, isHop) {
    var box = byId('ccaLog');
    if (!box) {
      return;
    }
    var ts = new Date().toTimeString().slice(0, 8);
    var div = document.createElement('div');
    div.className = 'log-entry' + (isHop ? ' hop' : '');
    div.textContent = '[' + ts + '] ' + msg;
    box.insertBefore(div, box.firstChild);
    while (box.children.length > 40) {
      box.removeChild(box.lastChild);
    }
  }

  function createNoiseBuffer(ctx) {
    var len = ctx.sampleRate * 2;
    var buf = ctx.createBuffer(1, len, ctx.sampleRate);
    var ch = buf.getChannelData(0);
    var i;
    for (i = 0; i < len; i++) {
      ch[i] = (Math.random() * 2 - 1) * 0.10;
    }
    return buf;
  }

  function buildAudioGraph() {
    var AudioCtx = window.AudioContext || window.webkitAudioContext;
    if (!AudioCtx) {
      return false;
    }
    var ctx = new AudioCtx();
    audio.ctx = ctx;

    // Desired MedRadio baseband telemetry proxy (680 Hz)
    audio.desiredOsc = ctx.createOscillator();
    audio.desiredOsc.type = 'sine';
    audio.desiredOsc.frequency.value = 680;
    audio.desiredGain = ctx.createGain();
    audio.desiredGain.gain.value = 0.26;
    audio.desiredOsc.connect(audio.desiredGain);
    audio.desiredOsc.start();

    // Co-channel LMR interferer proxy (215 Hz sawtooth)
    audio.interfOsc = ctx.createOscillator();
    audio.interfOsc.type = 'sawtooth';
    audio.interfOsc.frequency.value = 215;
    audio.interfGain = ctx.createGain();
    audio.interfGain.gain.value = 0.0;
    audio.interfOsc.connect(audio.interfGain);
    audio.interfOsc.start();

    // Thermal receiver noise floor
    audio.noiseNode = ctx.createBufferSource();
    audio.noiseNode.buffer = createNoiseBuffer(ctx);
    audio.noiseNode.loop = true;
    audio.noiseGain = ctx.createGain();
    audio.noiseGain.gain.value = 0.06;
    audio.noiseNode.connect(audio.noiseGain);
    audio.noiseNode.start();

    // 3-channel merger: Ch0 = d(n) primary, Ch1 = x(n) ref, Ch2 = s(n) ground truth
    audio.merger = ctx.createChannelMerger(3);
    audio.desiredGain.connect(audio.merger, 0, 0);
    audio.noiseGain.connect(audio.merger, 0, 0);
    audio.interfGain.connect(audio.merger, 0, 0);
    audio.interfGain.connect(audio.merger, 0, 1);
    audio.desiredGain.connect(audio.merger, 0, 2);

    // 10 ms CCA RMS Energy Detector (512 samples @ 48 kHz = 10.67 ms)
    audio.analyser = ctx.createAnalyser();
    audio.analyser.fftSize = 512;
    audio.timeBuf = new Float32Array(audio.analyser.fftSize);
    audio.desiredGain.connect(audio.analyser);
    audio.noiseGain.connect(audio.analyser);
    audio.interfGain.connect(audio.analyser);

    // 64-Tap NLMS Adaptive Canceller
    audio.nlmsProc = ctx.createScriptProcessor(512, 3, 1);
    audio.nlmsProc.onaudioprocess = function (evt) {
      var dIn = evt.inputBuffer.getChannelData(0);
      var xIn = evt.inputBuffer.getChannelData(1);
      var sIn = evt.inputBuffer.getChannelData(2);
      var out = evt.outputBuffer.getChannelData(0);
      var len = dIn.length;
      var n, k, y, e, normSq, step, dSample, xSample, sSample;
      var sigPow = 1e-9;
      var preErrPow = 1e-9;
      var postErrPow = 1e-9;

      for (n = 0; n < len; n++) {
        dSample = dIn[n];
        xSample = xIn[n];
        sSample = sIn[n];

        for (k = NLMS_TAPS - 1; k > 0; k--) {
          xHist[k] = xHist[k - 1];
        }
        xHist[0] = xSample;

        y = 0;
        normSq = NLMS_EPS;
        for (k = 0; k < NLMS_TAPS; k++) {
          y += weights[k] * xHist[k];
          normSq += xHist[k] * xHist[k];
        }

        e = dSample - y;
        if (state.nlmsEnabled) {
          step = (state.mu * e) / normSq;
          for (k = 0; k < NLMS_TAPS; k++) {
            weights[k] += step * xHist[k];
          }
          out[n] = e;
        } else {
          out[n] = dSample;
        }

        sigPow += sSample * sSample;
        preErrPow += (dSample - sSample) * (dSample - sSample);
        postErrPow += (out[n] - sSample) * (out[n] - sSample);

        if (n < 256) {
          scopeRaw[n] = dSample;
          scopeClean[n] = out[n];
        }
      }

      state.preSnrDb = 10 * Math.log10(sigPow / preErrPow);
      state.postSnrDb = 10 * Math.log10(sigPow / postErrPow);
      state.nlmsGainDb = Math.max(0, state.postSnrDb - state.preSnrDb);
    };

    var comp = ctx.createDynamicsCompressor();
    comp.threshold.value = -6;
    comp.ratio.value = 10;

    audio.monitorGain = ctx.createGain();
    audio.monitorGain.gain.value = state.audioMonitor ? 0.75 : 0.0;

    audio.merger.connect(audio.nlmsProc);
    audio.nlmsProc.connect(audio.monitorGain);
    audio.monitorGain.connect(comp);
    comp.connect(ctx.destination);

    syncChannelPhysics();
    return true;
  }

  function isCurrentChannelJammed() {
    if (Math.abs(state.freqMhz - 453.225) < 0.01) {
      return true;
    }
    return state.jammedFreqMhz !== null && Math.abs(state.freqMhz - state.jammedFreqMhz) < 0.0005;
  }

  function syncChannelPhysics() {
    state.tissueAttenDb = computeTissueAttenDb(state.freqMhz, state.tissueDepthMm);
    var desiredAmp = clamp(0.45 * Math.pow(10, -state.tissueAttenDb / 40), 0.08, 0.45);
    var isStress = Math.abs(state.freqMhz - 453.225) < 0.01;
    var jammed = isCurrentChannelJammed();
    var interfAmp = jammed ? (isStress ? 0.70 : 0.52) : 0.0;

    if (audio.ctx) {
      var now = audio.ctx.currentTime;
      audio.desiredGain.gain.setTargetAtTime(desiredAmp, now, 0.02);
      audio.interfGain.gain.setTargetAtTime(interfAmp, now, 0.02);
    }

    var elLoss = byId('valTissueLoss');
    var elJam = byId('valJammedCh');
    if (elLoss) elLoss.textContent = state.tissueAttenDb.toFixed(2) + ' dB';
    if (elJam) {
      if (isStress) {
        elJam.textContent = '453.225 MHz (LMR)';
      } else if (state.jammedFreqMhz !== null) {
        elJam.textContent = formatFreq(state.jammedFreqMhz);
      } else {
        elJam.textContent = 'None';
      }
    }

    updateJsonPreview();
  }

  function selectChannel(freqMhz, reason) {
    state.freqMhz = freqMhz;
    var buttons = document.querySelectorAll('.preset-btn');
    var i, btn, f;
    for (i = 0; i < buttons.length; i++) {
      btn = buttons[i];
      f = parseFloat(btn.getAttribute('data-freq'));
      if (Math.abs(f - freqMhz) < 0.0001) {
        btn.classList.add('active');
      } else {
        btn.classList.remove('active');
      }
    }
    var lbl = byId('lblActiveFreq');
    if (lbl) {
      lbl.textContent = formatFreq(freqMhz);
    }
    if (reason) {
      addLog(reason, true);
    }
    syncChannelPhysics();
  }

  function runCcaCheck() {
    if (!state.running || !audio.analyser || !audio.timeBuf) {
      return;
    }
    audio.analyser.getFloatTimeDomainData(audio.timeBuf);
    var i, sum = 0;
    for (i = 0; i < audio.timeBuf.length; i++) {
      sum += audio.timeBuf[i] * audio.timeBuf[i];
    }
    var rms = Math.sqrt(sum / audio.timeBuf.length) + 1e-6;
    var dbm = clamp(-108 + (20 * Math.log10(rms / 0.02)), -115, -45);
    state.rmsDbm = dbm;

    var busy = dbm > state.ccaThreshDbm;
    var badge = byId('ccaBadge');
    var bar = byId('ccaEnergyBar');
    var valDbm = byId('valRmsDbm');

    if (valDbm) valDbm.textContent = dbm.toFixed(1) + ' dBm';
    if (badge) {
      badge.textContent = busy ? 'INTERFERENCE > THRESHOLD' : 'CHANNEL CLEAR';
      badge.className = 'cca-pill ' + (busy ? 'cca-busy' : 'cca-clear');
    }
    if (bar) {
      var pct = clamp(((dbm + 115) / 70) * 100, 3, 100);
      bar.style.width = pct.toFixed(1) + '%';
      bar.style.background = busy ? '#f43f5e' : '#10b981';
    }

    var nowMs = Date.now();
    var onHopPair = Math.abs(state.freqMhz - HOP_PAIR_A) < 0.001 || Math.abs(state.freqMhz - HOP_PAIR_B) < 0.001;
    if (busy && state.autoHop && onHopPair && (nowMs - state.lastHopMs > 700)) {
      state.lastHopMs = nowMs;
      state.hopCount += 1;
      var nextFreq = Math.abs(state.freqMhz - HOP_PAIR_A) < 0.001 ? HOP_PAIR_B : HOP_PAIR_A;
      var hopEl = byId('valHopCount');
      if (hopEl) hopEl.textContent = String(state.hopCount);
      selectChannel(nextFreq, 'CCA ' + dbm.toFixed(1) + ' dBm > ' + state.ccaThreshDbm + ' dBm -> Hopped to ' + formatFreq(nextFreq));
    }
  }

  function updateJsonPreview() {
    var el = byId('jsonPreview');
    if (!el) {
      return;
    }
    var payload = {
      endpoint: 'POST /v1/medradio/link-budget',
      request: {
        frequency_mhz: state.freqMhz,
        tissue_depth_mm: state.tissueDepthMm,
        noise_floor_dbm: Number(state.rmsDbm.toFixed(1))
      },
      live_estimate: {
        dielectric_tissue_attenuation_db: Number(state.tissueAttenDb.toFixed(2)),
        post_nlms_snr_improvement_db: Number(state.nlmsGainDb.toFixed(2)),
        recommended_channel_mhz: state.rmsDbm > state.ccaThreshDbm ? (state.freqMhz === HOP_PAIR_A ? HOP_PAIR_B : HOP_PAIR_A) : state.freqMhz
      }
    };
    el.textContent = JSON.stringify(payload, null, 2);
  }

  function drawScopes() {
    var scope = byId('scopeCanvas');
    if (scope && scope.getContext) {
      var ctx = scope.getContext('2d');
      var w = scope.width;
      var h = scope.height;
      ctx.clearRect(0, 0, w, h);

      ctx.strokeStyle = '#1e2c40';
      ctx.lineWidth = 1;
      ctx.beginPath();
      ctx.moveTo(0, h / 2);
      ctx.lineTo(w, h / 2);
      ctx.stroke();

      var i, x, y;
      ctx.strokeStyle = 'rgba(244, 63, 94, 0.55)';
      ctx.lineWidth = 1.5;
      ctx.beginPath();
      for (i = 0; i < 256; i++) {
        x = (i / 255) * w;
        y = (h / 2) - (scopeRaw[i] * (h * 0.42));
        if (i === 0) ctx.moveTo(x, y);
        else ctx.lineTo(x, y);
      }
      ctx.stroke();

      ctx.strokeStyle = '#22d3ee';
      ctx.lineWidth = 2;
      ctx.beginPath();
      for (i = 0; i < 256; i++) {
        x = (i / 255) * w;
        y = (h / 2) - (scopeClean[i] * (h * 0.42));
        if (i === 0) ctx.moveTo(x, y);
        else ctx.lineTo(x, y);
      }
      ctx.stroke();
    }

    var wCanvas = byId('weightsCanvas');
    if (wCanvas && wCanvas.getContext) {
      var wCtx = wCanvas.getContext('2d');
      var ww = wCanvas.width;
      var wh = wCanvas.height;
      wCtx.clearRect(0, 0, ww, wh);
      wCtx.strokeStyle = '#1e2c40';
      wCtx.beginPath();
      wCtx.moveTo(0, wh / 2);
      wCtx.lineTo(ww, wh / 2);
      wCtx.stroke();

      var barW = ww / NLMS_TAPS;
      var t, bh;
      wCtx.fillStyle = '#f59e0b';
      for (t = 0; t < NLMS_TAPS; t++) {
        bh = clamp(weights[t] * (wh * 0.45), -(wh * 0.45), wh * 0.45);
        wCtx.fillRect(t * barW + 1, (wh / 2) - (bh > 0 ? bh : 0), Math.max(2, barW - 2), Math.abs(bh));
      }
    }

    var elPre = byId('valPreSnr');
    var elPost = byId('valPostSnr');
    var elGain = byId('valNlmsGain');
    if (elPre) elPre.textContent = state.preSnrDb.toFixed(1) + ' dB';
    if (elPost) elPost.textContent = state.postSnrDb.toFixed(1) + ' dB';
    if (elGain) elGain.textContent = '+' + state.nlmsGainDb.toFixed(1) + ' dB';

    window.requestAnimationFrame(drawScopes);
  }

  document.addEventListener('DOMContentLoaded', function () {
    var btnPower = byId('btnPower');
    var statusPill = byId('engineStatus');
    var sliderThresh = byId('sliderThresh');
    var sliderMu = byId('sliderMu');
    var sliderDepth = byId('sliderDepth');
    var btnAutoHop = byId('btnAutoHop');
    var btnInterf = byId('btnInterferer');
    var btnClear = byId('btnClearInterf');
    var btnNlms = byId('btnNlmsToggle');
    var btnAudio = byId('btnAudioMonitor');
    var btnCopy = byId('btnCopyJson');
    var threshLine = byId('ccaThreshLine');

    if (threshLine) {
      threshLine.style.left = clamp(((state.ccaThreshDbm + 115) / 70) * 100, 0, 100).toFixed(1) + '%';
    }

    var presets = document.querySelectorAll('.preset-btn');
    var i;
    for (i = 0; i < presets.length; i++) {
      presets[i].addEventListener('click', function () {
        var f = parseFloat(this.getAttribute('data-freq'));
        selectChannel(f, 'Preset selected: ' + formatFreq(f));
      });
    }

    if (btnPower) {
      btnPower.addEventListener('click', function () {
        if (!state.running) {
          if (!audio.ctx) {
            buildAudioGraph();
          }
          if (audio.ctx && audio.ctx.state === 'suspended') {
            audio.ctx.resume();
          }
          state.running = true;
          btnPower.textContent = 'Stop DSP Engine';
          btnPower.className = 'btn btn-primary running';
          if (statusPill) {
            statusPill.textContent = 'LIVE DSP';
            statusPill.className = 'status-pill status-on';
          }
          if (!ccaTimer) {
            ccaTimer = setInterval(runCcaCheck, 10);
          }
          addLog('DSP Engine & 10 ms LBT/CCA monitor active', false);
        } else {
          state.running = false;
          if (ccaTimer) {
            clearInterval(ccaTimer);
            ccaTimer = null;
          }
          if (audio.ctx && audio.ctx.state === 'running') {
            audio.ctx.suspend();
          }
          btnPower.textContent = 'Start DSP Engine';
          btnPower.className = 'btn btn-primary';
          if (statusPill) {
            statusPill.textContent = 'STANDBY';
            statusPill.className = 'status-pill status-off';
          }
        }
      });
    }

    if (sliderThresh) {
      sliderThresh.addEventListener('input', function () {
        state.ccaThreshDbm = parseInt(sliderThresh.value, 10);
        var lbl = byId('lblThresh');
        var val = byId('valThreshDbm');
        if (lbl) lbl.textContent = state.ccaThreshDbm + ' dBm';
        if (val) val.textContent = state.ccaThreshDbm.toFixed(1) + ' dBm';
        if (threshLine) {
          threshLine.style.left = clamp(((state.ccaThreshDbm + 115) / 70) * 100, 0, 100).toFixed(1) + '%';
        }
      });
    }

    if (sliderMu) {
      sliderMu.addEventListener('input', function () {
        state.mu = parseFloat(sliderMu.value);
        var lbl = byId('lblMu');
        if (lbl) lbl.textContent = state.mu.toFixed(3);
      });
    }

    if (sliderDepth) {
      sliderDepth.addEventListener('input', function () {
        state.tissueDepthMm = parseInt(sliderDepth.value, 10);
        var lbl = byId('lblDepth');
        if (lbl) lbl.textContent = state.tissueDepthMm + ' mm';
        syncChannelPhysics();
      });
    }

    if (btnAutoHop) {
      btnAutoHop.addEventListener('click', function () {
        state.autoHop = !state.autoHop;
        btnAutoHop.textContent = 'LBT Auto-Hop (418.08125 <-> 418.1375): ' + (state.autoHop ? 'ON' : 'OFF');
        btnAutoHop.className = 'btn btn-toggle' + (state.autoHop ? ' active' : '');
      });
    }

    if (btnInterf) {
      btnInterf.addEventListener('click', function () {
        state.jammedFreqMhz = state.freqMhz;
        addLog('Injected co-channel interferer on ' + formatFreq(state.freqMhz), true);
        syncChannelPhysics();
      });
    }

    if (btnClear) {
      btnClear.addEventListener('click', function () {
        state.jammedFreqMhz = null;
        addLog('Cleared co-channel interference', false);
        syncChannelPhysics();
      });
    }

    if (btnNlms) {
      btnNlms.addEventListener('click', function () {
        state.nlmsEnabled = !state.nlmsEnabled;
        btnNlms.textContent = 'NLMS Filter: ' + (state.nlmsEnabled ? 'ON' : 'OFF');
        btnNlms.className = 'seg-btn' + (state.nlmsEnabled ? ' active' : '');
      });
    }

    if (btnAudio) {
      btnAudio.addEventListener('click', function () {
        state.audioMonitor = !state.audioMonitor;
        btnAudio.textContent = 'Audio Monitor: ' + (state.audioMonitor ? 'ON' : 'OFF');
        btnAudio.className = 'seg-btn' + (state.audioMonitor ? ' active' : '');
        if (audio.ctx && audio.monitorGain) {
          audio.monitorGain.gain.setTargetAtTime(state.audioMonitor ? 0.75 : 0.0, audio.ctx.currentTime, 0.02);
        }
      });
    }

    if (btnCopy) {
      btnCopy.addEventListener('click', function () {
        var jsonBox = byId('jsonPreview');
        if (jsonBox && navigator.clipboard) {
          navigator.clipboard.writeText(jsonBox.textContent);
          btnCopy.textContent = 'Copied!';
          setTimeout(function () {
            btnCopy.textContent = 'Copy JSON';
          }, 1200);
        }
      });
    }

    syncChannelPhysics();
    window.requestAnimationFrame(drawScopes);
  });
})();
