"""
Literal, line-by-line transliterations of the two MATLAB scripts in
``matlab_legacy/``. They are deliberately *not* cleaned up, so they can be
checked against the .m files by eye. The tests compare the refactored
package against them.

Each function returns a dict with the same yearly arrays as MATLAB
(``HUtime``, ``TrN``, ``SUtime``, ...).
"""

import math

import numpy as np


def ehlert_levermann_temp():
    """compute_analytic_solution_Ehlert_and_Leverman_temp.m"""
    tempevl = True
    FWforce = True
    diffusivity = "constant energy"
    C1 = 0.1
    grav = 9.81
    Htopo = 4000
    Bwidth = 1e7
    LN = 3.34 * 1e6
    LU = 8.9 * 1e6
    LS = 3.34 * 1e6
    LyN = 1.5 * 1e6
    rho0 = 1027
    S0 = 35
    alpha_T = 2.1e-4
    beta_S = 8e-4
    f0 = 7.5e-5
    fbeta = 2e-11
    kappa_cnst = 4.2e-5
    epsilon = 1e-3
    N0 = 8e-3
    a0 = 1e-5
    tau = 0.085
    FN = 0.1 * 1e6
    FNd = 0
    FNFW = 0
    FNFW_cap = 2e6
    FS = 0.1 * 1e6
    gammau = 1 / (5 * 365 * 86400)
    gamman = 1 / (5 * 365 * 86400)
    gammas = 1 / (5 * 365 * 86400)
    TUrelax = 20
    TNrelax = 3
    TSrelax = 7
    SN = SU = SS = SD = 35
    TN, TS, TU, TD = 5, 7, 12.5, 2
    H_pyc = 500
    VU = LU * Bwidth * H_pyc
    VN = LN * Bwidth * Htopo
    VS = LS * Bwidth * Htopo
    VD = LU * Bwidth * (Htopo - H_pyc)
    yearinsec = 360 * 86400
    deltat = 15 * 86400
    time = 0
    iind = 1
    out = {k: [] for k in "Fwater HUtime TrN TrW TrE TrU SUtime SNtime SStime SDtime drho drhoD drhoSO TUtime TNtime TStime TDtime".split()}

    for ind in range(1, 24000 + 1):
        delta_rho = rho0 * (beta_S * (SN - SU) - alpha_T * (TN - TU))
        delta_rho_SO = rho0 * (beta_S * (SS - SU) - alpha_T * (TS - TU))
        delta_rho_D = rho0 * (beta_S * (SN - SD) - alpha_T * (TN - TD))
        if diffusivity == "constant diff":
            kappa_v = kappa_cnst
        elif diffusivity == "N2 dependent":
            kappa_v = a0 * (math.sqrt(grav * delta_rho / (rho0 * H_pyc)) / N0) ** (-1)
        elif diffusivity == "constant energy":
            kappa_v = epsilon / (grav * delta_rho)
        phi_N = C1 * grav * delta_rho * H_pyc * H_pyc / (rho0 * fbeta * LyN)
        phi_Up = LU * Bwidth * kappa_v / H_pyc
        phi_Ek = Bwidth * tau / (f0 * rho0)
        phi_GM1 = 0.01 * Bwidth * (grav * delta_rho_SO / rho0) * H_pyc * H_pyc / (f0 * LS)
        H_pyc_new = H_pyc + (deltat / (Bwidth * LU)) * (phi_Up + phi_Ek - phi_GM1 - phi_N)
        H_deep = Htopo - H_pyc_new
        VUSU, VNSN, VSSS, VDSD = VU * SU, VN * SN, VS * SS, VD * SD
        if tempevl:
            VUTU, VNTN, VSTS, VDTD = VU * TU, VN * TN, VS * TS, VD * TD
        VUSUnew = VUSU + deltat * (phi_Up * SD + phi_Ek * SS - SU * (phi_N + phi_GM1) + S0 * (FN + FS))
        VNSNnew = VNSN + deltat * (phi_N * (SU - SN) - S0 * (FN + FNFW))
        VSSSnew = VSSS + deltat * (phi_Ek * (SD - SS) + phi_GM1 * (SU - SS) - S0 * FS)
        VDSDnew = VDSD + deltat * (phi_N * SN + phi_GM1 * SS - SD * (phi_Up + phi_Ek))
        if tempevl:
            VUTUnew = VUTU + deltat * (phi_Up * TD + phi_Ek * TS - TU * (phi_N + phi_GM1) + gammau * VU * (TUrelax - TU))
            VNTNnew = VNTN + deltat * (phi_N * (TU - TN) + gamman * VN * (TNrelax - TN))
            VSTSnew = VSTS + deltat * (phi_Ek * (TD - TS) + phi_GM1 * (TU - TS) + gammas * VS * (TSrelax - TS))
            VDTDnew = VDTD + deltat * (phi_N * TN + phi_GM1 * TS - TD * (phi_Up + phi_Ek))
        H_pyc = H_pyc_new
        VUSU, VNSN, VSSS, VDSD = VUSUnew, VNSNnew, VSSSnew, VDSDnew
        if tempevl:
            VUTU, VNTN, VSTS, VDTD = VUTUnew, VNTNnew, VSTSnew, VDTDnew
        VU = LU * Bwidth * H_pyc
        VN = LN * Bwidth * Htopo
        VS = LS * Bwidth * Htopo
        VD = LU * Bwidth * H_deep
        SU, SN, SS, SD = VUSU / VU, VNSN / VN, VSSS / VS, VDSD / VD
        if tempevl:
            TU, TN, TS, TD = VUTU / VU, VNTN / VN, VSTS / VS, VDTD / VD
        time = time + deltat
        if time % yearinsec == 0:
            if FWforce:
                if iind % 100 == 0:
                    FNd = FNFW
                FNFW = FNd + (1 * FNFW_cap) * (iind % 100) / 99
                if 500 < iind < 550:
                    FNFW = 1.0 * FNFW_cap
                else:
                    FNFW = 0.0 * FNFW_cap
            out["Fwater"].append(FNFW)
            out["HUtime"].append(H_pyc)
            out["TrN"].append(phi_N)
            out["TrW"].append(phi_Ek)
            out["TrE"].append(phi_GM1)
            out["TrU"].append(phi_Up)
            out["SUtime"].append(SU)
            out["SNtime"].append(SN)
            out["SStime"].append(SS)
            out["SDtime"].append(SD)
            out["drho"].append(delta_rho)
            out["drhoD"].append(delta_rho_D)
            out["drhoSO"].append(delta_rho_SO)
            out["TUtime"].append(TU)
            out["TNtime"].append(TN)
            out["TStime"].append(TS)
            out["TDtime"].append(TD)
            iind = iind + 1
    return {k: np.array(v) for k, v in out.items()}


def ehlert_levermann_temp_sosinking():
    """compute_analytic_solution_Ehlert_and_Leverman_temp_SOsinking.m"""
    tempevl = True
    FWforce = True
    AADW = 1
    diffusivity = "constant diff"
    C1 = 0.1
    grav = 9.81
    Htopo = 5000
    Bwidth = 1e7
    LN = 3.34 * 1e6
    LU = 8.9 * 1e6
    LS = 3.34 * 1e6
    LyN = 1.5 * 1e6
    rho0 = 1027
    S0 = 35
    alpha_T = 2.1e-4
    beta_S = 8e-4
    f0 = 7.5e-5
    fbeta = 2e-11
    kappa_cnst = 4.2e-5
    epsilon = 1e-3
    tau = 0.1
    FN = 0.2 * 1e6
    FNd = 0
    FNFW = 0
    FNFW_cap = 2 * 1e6
    FS = 0.2 * 1e6
    gammau = 1 / (5 * 365 * 86400)
    gamman = 1 / (5 * 365 * 86400)
    gammas = 1 / (5 * 365 * 86400)
    TUrelax = 20.5
    TNrelax = 5
    TSrelax = 0.5
    SN = SU = SS = SD = 35
    TN, TS, TU, TD = 7, 1, 12.5, 3
    H_pyc = 500
    H_deep = Htopo - H_pyc
    if AADW:
        H_AADW = 1000.0
        H_deep = Htopo - H_pyc - H_AADW
        VA = LU * Bwidth * H_AADW
    VU = LU * Bwidth * H_pyc
    VN = LN * Bwidth * Htopo
    VS = LS * Bwidth * Htopo
    if AADW:
        VS = VS + VA
    VD = LU * Bwidth * H_deep
    yearinsec = 360 * 86400
    deltat = 15 * 86400
    time = 0
    iind = 1
    yearlength = 3000
    keys = "Fwater HUtime TrN TrW TrE TrU SUtime SNtime SStime SDtime hAADWtime hPYCtime hDEEPtime TrI drho drhoD drhoSO TUtime TNtime TStime TDtime"
    out = {k: [] for k in keys.split()}

    for ind in range(1, int(yearlength * yearinsec / deltat) + 1):
        delta_rho = rho0 * (beta_S * (SN - SU) - alpha_T * (TN - TU))
        delta_rho_SO = rho0 * (beta_S * (SS - SU) - alpha_T * (TS - TU))
        delta_rho_D = rho0 * (beta_S * (SN - SD) - alpha_T * (TN - TD))
        if AADW:
            delta_rho_SO2 = rho0 * (beta_S * (SS - SD) - alpha_T * (TS - TD))
        if diffusivity == "constant diff":
            kappa_v = kappa_cnst
            if AADW:
                kappa_v2 = epsilon / (grav * delta_rho_SO2)
        phi_N = C1 * grav * delta_rho * H_pyc * H_pyc / (rho0 * fbeta * LyN)
        if delta_rho < 0:
            break  # MATLAB: display('MI'), return
        phi_Up = LU * Bwidth * kappa_v / H_pyc
        phi_Ek = Bwidth * tau / (f0 * rho0)
        phi_GM1 = 0.01 * Bwidth * (grav * delta_rho_SO / rho0) * H_pyc * H_pyc / (f0 * LS)
        if AADW:
            phi_GM2 = 0.01 * Bwidth * (grav * delta_rho_SO2 / rho0) * H_deep * H_deep / (f0 * LS)
            phi_ITU = LU * Bwidth * kappa_v2 / H_deep
            if math.isinf(phi_ITU):
                phi_ITU = 0.0
        H_pyc_new = H_pyc + (deltat / (Bwidth * LU)) * (phi_Up + phi_Ek - phi_GM1 - phi_N)
        H_pyc = H_pyc_new
        if AADW:
            H_deep_new = H_deep + (deltat / (Bwidth * LU)) * (-phi_GM2 + phi_ITU + phi_N - phi_Up)
            H_AADW = Htopo - H_pyc_new - H_deep_new
            H_deep = H_deep_new
            if H_AADW < 0:
                phi_ITU = 0.0  # (no effect: recomputed next step)
        else:
            H_deep = Htopo - H_pyc_new
        VUSU, VNSN, VSSS, VDSD = VU * SU, VN * SN, VS * SS, VD * SD
        if tempevl:
            VUTU, VNTN, VSTS, VDTD = VU * TU, VN * TN, VS * TS, VD * TD
        VUSUnew = VUSU + deltat * (phi_Up * SD + phi_Ek * SS - SU * (phi_N + phi_GM1) + S0 * (FN + FS))
        VNSNnew = VNSN + deltat * (phi_N * (SU - SN) - S0 * (FN + FNFW))
        if AADW:
            VSSSnew = VSSS + deltat * (phi_Ek * (-SS) + phi_GM1 * (SU) + phi_GM2 * (SD) - phi_ITU * SS - S0 * FS)
            VDSDnew = VDSD + deltat * (phi_N * SN - phi_GM2 * SD - SD * (phi_Up) + phi_ITU * SS)
        if tempevl:
            VUTUnew = VUTU + deltat * (phi_Up * TD + phi_Ek * TS - TU * (phi_N + phi_GM1) + gammau * VU * (TUrelax - TU))
            VNTNnew = VNTN + deltat * (phi_N * (TU - TN) + gamman * VN * (TNrelax - TN))
            if AADW:
                VSTSnew = VSTS + deltat * (phi_Ek * (-TS) + phi_GM1 * (TU) + phi_GM2 * (TD) - phi_ITU * TS + gammas * VS * (TSrelax - TS))
                VDTDnew = VDTD + deltat * (phi_N * TN - phi_GM2 * TD - TD * (phi_Up) + phi_ITU * TS)
        VUSU, VNSN, VSSS, VDSD = VUSUnew, VNSNnew, VSSSnew, VDSDnew
        if tempevl:
            VUTU, VNTN, VSTS, VDTD = VUTUnew, VNTNnew, VSTSnew, VDTDnew
        VU = LU * Bwidth * H_pyc
        VN = LN * Bwidth * Htopo
        VS = LS * Bwidth * Htopo
        VD = LU * Bwidth * H_deep
        if AADW:
            VS = VS + LU * Bwidth * H_AADW
        SU, SN, SS, SD = VUSU / VU, VNSN / VN, VSSS / VS, VDSD / VD
        if tempevl:
            TU, TN, TS, TD = VUTU / VU, VNTN / VN, VSTS / VS, VDTD / VD
        time = time + deltat
        if time % yearinsec == 0:
            if FWforce:
                if iind % 100 == 0:
                    FNd = FNFW
                FNFW = FNd + (1 * FNFW_cap) * (iind % 100) / 99
                if 500 < iind < 650:
                    FNFW = 1.0 * FNFW_cap
                elif 1600 < iind < 1750:
                    FNFW = 1.0 * FNFW_cap
                else:
                    FNFW = 0.0 * FNFW_cap
            out["Fwater"].append(FNFW)
            out["HUtime"].append(H_pyc)
            out["TrN"].append(phi_N)
            out["TrW"].append(phi_Ek)
            out["TrE"].append(phi_GM1)
            out["TrU"].append(phi_Up)
            out["SUtime"].append(SU)
            out["SNtime"].append(SN)
            out["SStime"].append(SS)
            out["SDtime"].append(SD)
            out["hAADWtime"].append(H_AADW)
            out["hPYCtime"].append(H_pyc)
            out["hDEEPtime"].append(H_deep)
            out["TrI"].append(phi_ITU)
            out["drho"].append(delta_rho)
            out["drhoD"].append(delta_rho_D)
            out["drhoSO"].append(delta_rho_SO)
            out["TUtime"].append(TU)
            out["TNtime"].append(TN)
            out["TStime"].append(TS)
            out["TDtime"].append(TD)
            iind = iind + 1
    return {k: np.array(v) for k, v in out.items()}
