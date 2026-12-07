# Sources of input data

Every input in `reproduce/inputs.py` and the model defaults traces to one of these.

| Input | Value used | Source |
|---|---|---|
| Epoxy (Araldite LY1564/Aradur 3487) eps', tan d at 2.45 GHz; CTE; Tg; FBG strains | 4.25, 0.01; 75 ue/K; 87 C; Fig. data | Li D et al., Sci Rep 12, 7504 (2022), doi:10.1038/s41598-022-11380-9 (CC BY 4.0) |
| Epoxy flexural modulus, K_IC | 3.1-3.3 GPa, 0.95-1.05 MPa m^0.5 | Huntsman, Araldite LY 1564 / Aradur 3487 technical data |
| Epoxy dielectric strength | 17.7 kV/mm | epoxy potting data sheet value (typical) |
| Epoxy eps*(cure, T, f), DGEBA/Jeffamine D-230 | Davidson-Cole table | Zong L, Kempel LC, Hawley MC, Polymer (2005), doi:10.1016/j.polymer.2005.01.083 |
| Epoxy eps*(cure, T, f), DGEBA/DDS | Davidson-Cole table | Zong et al. 2004 data set: check against the 2005 paper before reuse |
| PEEK 450G Tg, CTE, conductivity, dielectric strength | 143 C, 55 ppm/K, 0.29 W/m/K, 23 kV/mm | Victrex PEEK 450G data sheet |
| PEEK E, nu, K_IC | 4.04 GPa, 0.34, 6.76 MPa m^0.5 | Lesiuk G et al., Eng Struct Technol 9 (2017), doi:10.3846/2029882X.2017.1417062 |
| PEEK eps', eps'' (X band) | 3.18, 0.0036 | NASA Technical Memorandum (2019) on PEEK 450G refractive index: full citation to add |
| T700S resistivity, CTE (axial), conductivity, diameter; T700S/epoxy 90-degree strength | 1.6e-5 ohm m, -0.38e-6/K, 9.4 W/m/K, 7 um; 81 MPa | Toray T700S data sheet |
| UD carbon/epoxy conductivity (Vf ~ 0.61) | 9,155-10,762 / 62-84 / 15-17 S/m | J Compos Sci 9, 212 (2025), doi:10.3390/jcs9050212 |
| Nominal Vf | 57.4 %, 57.7 % | Hexcel HexPly 8552 data sheet (AS4, IM7) |
| Nominal Vf | about 65 % | Hernandez TPA, Mills AR, Yazdani Nezhad H, Compos Struct 261, 113289 (2021) |
| Local Vf in bundles | 0.45-0.74 | Gommer F, Endruweit A, Long AC, Compos Sci Technol (2014), doi:10.1016/j.compscitech.2014.05.008 |
| Thick-laminate centre peaks and ILSS | 91 C (6 mm), 159 C (25 mm); 53/46/36 MPa | Esposito L et al., Int J Adv Manuf Technol 87, 2213 (2016), via Mgbemena CO et al., Compos A 115, 88 (2018) |
| Microwave penetration in CFRP | about 2 mm | Kwak M et al., Compos A (2015), doi:10.1016/j.compositesa.2015.04.007 |
| Field enhancement fit | 1.2 (h/r + 2.15)^0.9 | Forbes RG, Edgcombe CJ, Valdre U, Ultramicroscopy 95, 57 (2003) |
| ISM bands | 902-928 MHz (Region 2), 2400-2500 MHz, 5725-5875 MHz | ITU Radio Regulations No. 5.150 |
| Variable-frequency range | 2-18 GHz | Ku HS et al., J Mater Process Technol (2001), doi:10.1016/S0924-0136(01)00642-2 |
| Source powers | 3 kW (2.455 GHz magnetron), 1 kW modules, 50-60 kW systems, 30 kW at 915 MHz | MKS AX2530 and SM-845; RFMW; RFHIC manufacturer data |
| Typical values chosen by the authors | fibre transverse E 15 GPa, CTE 7e-6/K; resin cp 1200 J/kg/K; cure kinetics 60 kJ/mol, 450 kJ/kg; eps' of the ply dielectric 12; in-process epoxy Tg 45 C, Gc 150 J/m^2 | stated in the paper's Methods |
