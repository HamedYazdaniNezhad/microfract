"""Published input values, each with its source (full references in the paper and in SOURCES.md)."""

# Li et al., Sci Rep 12, 7504 (2022): LY1564/Aradur 3487 epoxy, eps' 4.25, tan d 0.01 (2.45 GHz), CTE 75 ue/K, Tg 87 C.
# Fibre Bragg grating strains (P_W, dT_C, strain ue) read from the paper's figures/tables.
FBG_NEAT = [(100, 5, 375), (100, 30, 2080), (440, 5, 320), (440, 21, 1700)]
FBG_BATIO3 = [(100, 5, 243), (100, 30, 2230), (440, 5, 330), (440, 21, 1225)]   # 15 wt% Si-BaTiO3
CTE_EPOXY = 75e-6

POLYMERS = {
    # E: Huntsman LY1564/3487 data (flexural 3.1-3.3 GPa); K_IC 0.95-1.05 MPa m^0.5
    "epoxy LY1564/3487 cured": dict(eps_real=4.25, eps_loss=0.0425, E=3.2e9, nu=0.35, alpha=75e-6, rho=1150, cp=1200),
    # Zong et al. (2005) DGEBA/Jeffamine, 0 % cure, 80 C, 2.45 GHz; modulus of a liquid-like resin set to 1 MPa (bound)
    "epoxy uncured 80 C": dict(eps_real=6.88, eps_loss=1.097, E=1e6, nu=0.49, alpha=None, rho=1150, cp=1800),
    # PEEK 450G: Victrex data sheet (CTE 55 ppm/K average below Tg, Tg 143 C); E, nu from Lesiuk et al. (2017);
    # eps', eps'' from the NASA technical memorandum (X band)
    "PEEK 450G": dict(eps_real=3.18, eps_loss=0.0036, E=4.04e9, nu=0.34, alpha=55e-6, rho=1300, cp=1340),
}

MATRICES_EM = {
    "epoxy cured": dict(eps_real=4.25, eps_loss=0.0425, E_bd=1.77e7, k=0.20),       # 17.7 kV/mm epoxy (data sheet value)
    "epoxy uncured 80 C": dict(eps_real=6.88, eps_loss=1.097, E_bd=1.77e7, k=0.20),
    "PEEK 450G": dict(eps_real=3.18, eps_loss=0.0036, E_bd=2.3e7, k=0.29),          # 23 kV/mm, Victrex 450G
}

# Unidirectional carbon/epoxy at Vf ~ 0.61 (J Compos Sci 9, 212 (2025), doi:10.3390/jcs9050212):
# 9,155-10,762 S/m along, 62-84 S/m across, 15-17 S/m through thickness.
SIGMA_L, SIGMA_T, VF_SIGMA = 1.0e4, 73.0, 0.61

# Cited nominal fibre volume fractions
CITED_VF = {"HexPly 8552/AS4": 0.5742, "HexPly 8552/IM7": 0.5770, "Toray T700S data": 0.60,
            "J Compos Sci 2025": 0.61, "Hernandez et al. 2021": 0.65}

# Esposito et al., Int J Adv Manuf Technol 87, 2213 (2016), as reported in Mgbemena et al., Compos A 115, 88 (2018):
# centre peak 91 C (6 mm) and 159 C (25 mm); ILSS 53, 46, 36 MPa at 6, 17, 25 mm.
ESPOSITO_CENTRE_6MM, ESPOSITO_CENTRE_25MM = 91.0, 159.0
