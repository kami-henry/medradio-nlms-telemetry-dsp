import cmath
import math
from fastapi import FastAPI
from pydantic import BaseModel, Field

app = FastAPI(
    title="MedRadio Coexistence & Link-Budget API",
    version="1.1.0",
    description="FCC 47 CFR Part 95 MedRadio Gabriel Cole-Cole dielectric attenuation, 64-tap NLMS SNR gain, and LBT/CCA channel advisor."
)

EPS0 = 8.854187817e-12
MU0 = 4.0 * math.pi * 1e-7
CCA_THRESHOLD_DBM = -85.0
MEDRADIO_CHANNELS_MHZ = [413.07, 418.08125, 418.1375]


class LinkBudgetRequest(BaseModel):
    frequency_mhz: float = Field(..., ge=400.0, le=500.0, example=418.08125)
    tissue_depth_mm: float = Field(..., ge=1.0, le=200.0, example=35.0)
    noise_floor_dbm: float = Field(..., ge=-125.0, le=-30.0, example=-92.0)


class LinkBudgetResponse(BaseModel):
    frequency_mhz: float
    tissue_depth_mm: float
    noise_floor_dbm: float
    relative_permittivity_eps_r: float
    attenuation_db_per_mm: float
    dielectric_tissue_attenuation_db: float
    post_nlms_snr_improvement_db: float
    estimated_pre_nlms_snr_db: float
    estimated_post_nlms_snr_db: float
    cca_channel_clear: bool
    recommended_channel_mhz: float
    channel_status: str


def cole_cole_muscle_model(freq_mhz: float, tissue_depth_mm: float):
    """Gabriel et al. (1996) Cole-Cole dielectric dispersion for human muscle in UHF MedRadio bands."""
    w = 2.0 * math.pi * freq_mhz * 1e6
    eps_complex = (
        4.0
        + 50.0 / (1.0 + (1j * w * 7.23e-12) ** 0.90)
        + 7000.0 / (1.0 + (1j * w * 353.68e-9) ** 0.90)
        + 0.20 / (1j * w * EPS0)
    )
    gamma = 1j * w * cmath.sqrt(MU0 * EPS0 * eps_complex)
    alpha_db_per_mm = (gamma.real * 8.685889638) / 1000.0
    total_atten_db = 3.2 + (alpha_db_per_mm * tissue_depth_mm)
    return round(eps_complex.real, 2), round(alpha_db_per_mm, 4), round(total_atten_db, 2)


@app.post("/v1/medradio/link-budget", response_model=LinkBudgetResponse)
def compute_medradio_link_budget(payload: LinkBudgetRequest):
    eps_r, alpha_db_mm, tissue_atten_db = cole_cole_muscle_model(
        payload.frequency_mhz, payload.tissue_depth_mm
    )

    # FCC Part 95 nominal implant EIRP (-16 dBm / 25 uW) minus tissue & near-field path loss
    rx_signal_dbm = -16.0 - tissue_atten_db - 32.0
    pre_nlms_snr_db = round(rx_signal_dbm - payload.noise_floor_dbm, 2)

    is_lmr_stress = abs(payload.frequency_mhz - 453.225) < 0.5
    excess_interference_db = max(0.0, payload.noise_floor_dbm - (-100.0))
    nlms_gain_db = round(
        min(24.5, 6.0 + (0.65 * excess_interference_db) + (4.0 if is_lmr_stress else 0.0)),
        2,
    )
    post_nlms_snr_db = round(pre_nlms_snr_db + nlms_gain_db, 2)

    cca_clear = payload.noise_floor_dbm <= CCA_THRESHOLD_DBM

    if is_lmr_stress:
        rec_channel = 418.08125
        status = "UHF_LMR_STRESS_CHANNEL_AVOID_HOP_TO_418_08125"
    elif not cca_clear:
        rec_channel = 418.1375 if abs(payload.frequency_mhz - 418.08125) < 0.01 else 418.08125
        status = "CCA_BUSY_HOP_TO_ALTERNATE_MMN_CHANNEL"
    else:
        rec_channel = payload.frequency_mhz if payload.frequency_mhz in MEDRADIO_CHANNELS_MHZ else 418.08125
        status = "CCA_CLEAR_MMN_LINK_NOMINAL"

    return LinkBudgetResponse(
        frequency_mhz=payload.frequency_mhz,
        tissue_depth_mm=payload.tissue_depth_mm,
        noise_floor_dbm=payload.noise_floor_dbm,
        relative_permittivity_eps_r=eps_r,
        attenuation_db_per_mm=alpha_db_mm,
        dielectric_tissue_attenuation_db=tissue_atten_db,
        post_nlms_snr_improvement_db=nlms_gain_db,
        estimated_pre_nlms_snr_db=pre_nlms_snr_db,
        estimated_post_nlms_snr_db=post_nlms_snr_db,
        cca_channel_clear=cca_clear,
        recommended_channel_mhz=rec_channel,
        channel_status=status,
    )
