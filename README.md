# MedRadio Coexistence & Adaptive NLMS DSP Bench 

Real-time **FCC 47 CFR Part 95 MedRadio** coexistence simulator and **64-tap NLMS adaptive interference canceller** built in zero-dependency vanilla HTML, CSS, JavaScript (Web Audio API), paired with a **Python FastAPI** link-budget microservice (`medradio_api.py`).

## Why It Matters
Implanted and body-worn Medical Micropower Network (MMN) links operate at ultra-low power (`-16 dBm` / `25 µW` EIRP) inside the `413–419 MHz` allocation while bordering high-power UHF Land Mobile Radio (LMR) channels (`453.225 MHz`). This bench models real-time **Listen-Before-Talk (LBT) / Clear Channel Assessment (CCA)** channel hopping, **Gabriel (1996) Cole-Cole dielectric muscle tissue attenuation**, and **64-tap Normalized Least Mean Squares (NLMS)** co-channel interference suppression directly in the browser.

## Architecture Highlights
- **FCC Part 95 Channel Presets:** One-click switching across `413.07 MHz` (MMN lower edge), `418.08125 MHz` ↔ `418.1375 MHz` (`56.25 kHz` narrowband agile hop pair), and `453.225 MHz` (UHF LMR coexistence stress-test)
- **10 ms LBT / CCA Monitor (`47 CFR § 95.2559`):** Real-time `AnalyserNode` RMS energy-threshold detector (`-105` to `-65 dBm`) that automatically hops across the `418.08125 ↔ 418.1375 MHz` pair when co-channel interference exceeds threshold
- **64-Tap NLMS Adaptive Canceller:** Live baseband interference cancellation with tunable step size (`μ`), ground-truth Pre/Post-NLMS SINIR telemetry, raw vs. recovered waveform scope, and live 64-tap weight convergence visualizer (`w[0..63]`)
- **Gabriel (1996) Cole-Cole Tissue Model:** Complex-permittivity muscle attenuation (`~0.1227 dB/mm` at `418 MHz` + `3.2 dB` skin-air boundary loss)
- **FastAPI Link-Budget Endpoint (`medradio_api.py`):** `POST /v1/medradio/link-budget` accepting `frequency_mhz`, `tissue_depth_mm`, and `noise_floor_dbm`, returning dielectric attenuation, post-NLMS SNR improvement, CCA status, and recommended channel

## Quick Start
- **Browser Demo:** Open the live GitHub Pages demo (or `index.html` locally), click **Start DSP Engine**, turn on **Audio Monitor**, and click **Inject Co-Channel Interferer on Active Ch** to watch the 10 ms LBT/CCA detector hop cleanly to the clear channel while the 64-tap NLMS weights adapt.
- **FastAPI Backend (Local):**
  ```bash
  pip install fastapi uvicorn
  uvicorn medradio_api:app --reload --port 8000
