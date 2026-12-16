# Literature map for the Southern Ocean wind/eddy control of D-O variability

Compiled 16 Dec 2026. It replaces nothing in `docs/pymoc_literature.md` (a list of PyMOC citations)
and supports the paper drafted in `docs/eddy_compensation_report/`. A longer critical assessment
(novelty, reviewer objections, venues) is in the survey doc
<https://claude.ai/artifact/Tpgo32zDSgYsU4NHfqPCE2>.

Status column: **abstract** = abstract or publisher summary read in this session;
**repo** = already cited with full details in the repo reports; **verify** = from general
knowledge or an audit list, details (journal, year) to be checked before citing. Volume and page
numbers are given only where they were checked.

## 1. Southern Ocean winds, the residual overturning and AMOC strength

| Reference | Relevance | Status |
|---|---|---|
| Toggweiler & Samuels (1995), *Deep-Sea Res. I* 42, 477–500 | Drake Passage winds drive the interhemispheric overturning | repo |
| Gnanadesikan (1999), *Science* 283, 2077–2079 | pycnocline theory: Ekman, eddy (K_gm) and northern sinking; τ/K scaling | repo |
| Marshall & Radko (2003), *J. Phys. Oceanogr.* 33, 2341–2354 | residual-mean channel theory used by pycno.nv | repo |
| Nikurashin & Vallis (2011, 2012), *J. Phys. Oceanogr.* | channel–basin theory the model implements | repo |
| Wolfe & Cessi (2014, 2015), *J. Phys. Oceanogr.* | salt-advection feedback and multiple regimes in the wind-driven adiabatic limit | abstract |
| Jochum & Eden (2015), *J. Climate* | AMOC almost insensitive to Southern Ocean winds; weak-wind upwelling moves to the Indo-Pacific | abstract |
| Kong & Jansen (2022), *J. Phys. Oceanogr.* 52, 759–774 | time-dependent MOC and pycnocline response to Southern Ocean winds (PyMOC) | abstract |
| Baker et al. (2025), *Nature* | Southern Ocean wind-driven upwelling keeps a weakened AMOC in 34 models | abstract |

## 2. Eddy compensation and eddy saturation

| Reference | Relevance | Status |
|---|---|---|
| Gent & McWilliams (1990), *J. Phys. Oceanogr.* | GM eddy parameterisation | verify |
| Visbeck, Marshall, Haine & Spall (1997), *J. Phys. Oceanogr.* 27, 381–402 | closure used in the Visbeck experiments | repo |
| Hallberg & Gnanadesikan (2006), *J. Phys. Oceanogr.* (MESO) | explicit eddies change the overturning's wind response | abstract |
| Meredith & Hogg (2006), *Geophys. Res. Lett.* | eddy saturation of the ACC | verify |
| Farneti et al. (2010), *J. Phys. Oceanogr.* | eddy-permitting CM2.4: weak residual response to stronger winds | abstract |
| Viebahn & Eden (2010), *Ocean Modelling* | eddy compensation in idealised models | verify |
| Abernathey, Marshall & Ferreira (2011), *J. Phys. Oceanogr.* | compensation depends on the surface boundary condition; cf. Visbeck needing the prognostic surface | abstract |
| Gent & Danabasoglu (2011), *J. Climate* | variable GM coefficient reproduces compensation in a climate model | verify |
| Hofmann & Morales Maqueda (2011), *Geophys. Res. Lett.* | variable eddy coefficient and the AMOC response to westerlies | abstract |
| Munday, Johnson & Marshall (2013), *J. Phys. Oceanogr.* | eddy saturation of equilibrated circumpolar currents | verify |
| Morrison & Hogg (2013), *J. Phys. Oceanogr.* | saturation (ACC) and compensation (MOC) differ | abstract |
| Gent (2016), *Annu. Rev. Mar. Sci.* | review: constant GM exaggerates the AMOC response to Southern Ocean winds | abstract |
| Bishop et al. (2016), *J. Phys. Oceanogr.* | compensation in an eddy-resolving climate simulation | verify |
| Mak et al. (2017, 2018), *J. Phys. Oceanogr.* (GEOMETRIC) | energy-constrained closure; candidate for stronger compensation | repo (2018) / verify (2017) |

## 3. D-O mechanisms and the Southern Ocean hypothesis

| Reference | Relevance | Status |
|---|---|---|
| Rahmstorf (2002), *Nature* 419, 207–214 | warm, cold and off modes of the glacial AMOC | repo |
| Buizert & Schmittner (2015), *Paleoceanography* 30, 1595–1612 | interstadial duration correlates with Antarctic climate; Southern Ocean warming (sea ice) and westerlies stabilise the AMOC | abstract |
| Böhm et al. (2015), *Nature* 517, 73–76; Henry et al. (2016), *Science* 353, 470–474 | active stadial AMOC, near-collapse in Heinrich stadials | repo |
| Banderas et al. (2012), *Clim. Past* | CO₂ and Southern Ocean winds in glacial abrupt change (EMIC) | abstract |
| Hines, Thompson & Adkins (2019), *Paleoceanogr. Paleoclimatol.* 34, 490–510 | glacial hysteresis from Southern Ocean surface buoyancy in a two-basin model | abstract |
| Klockmann et al. (2018), *Clim. Past*; Klockmann et al. (2020), *Geophys. Res. Lett.* | spontaneous oscillations in MPI-ESM; subpolar gyre coupling | 2020 abstract / 2018 verify |
| Zhang et al. (2017), *Nat. Geosci.*; Vettoretti et al. (2022), *Nat. Geosci.* | CO₂ control of abrupt changes and spontaneous oscillations | abstract |
| Armstrong et al. (2022), *Clim. Dyn.* | salt oscillator in HadCM3B | abstract |
| Li & Born (2019), *Quat. Sci. Rev.*; Menviel et al. (2020), *Nat. Rev. Earth Environ.* | reviews of D-O mechanisms | abstract |
| Malmierca-Vallet et al. (2023), *Clim. Past* | D-O events in climate models: review and MIS3 protocol | verify |
| Willeit et al. (2024), *Clim. Past* | surface buoyancy flux controls where millennial AMOC variations occur (cf. the 0.01–0.03 Sv hydrology sensitivity) | abstract |
| Nadeau, Jansen & Grégorio (2025), *J. Climate* 38, 3169–3184 | global temperature control of D-O (three-box + idealized GCM); the model pycno.nv extends | abstract |

## 4. Bipolar seesaw and Antarctic–Greenland coupling

| Reference | Relevance | Status |
|---|---|---|
| Stocker & Johnsen (2003), *Paleoceanography* | thermal bipolar seesaw: southern heat reservoir integrating the northern anomaly | verify |
| EPICA Community Members (2006), *Nature* | Antarctic warming amplitude proportional to Greenland stadial duration | verify |
| Pedro et al. (2018), *Quat. Sci. Rev.* | process understanding of interhemispheric coupling | abstract |
| Buizert et al. (2018), *Nature* | abrupt shifts of the southern westerlies forced from the north | abstract |
| Thompson, Hines & Adkins (2019), *J. Climate* | Southern Ocean mechanism for the seesaw phasing | repo (`pymoc_literature.md`) |

## 5. Glacial abyssal stratification and Antarctic sea ice / brine

| Reference | Relevance | Status |
|---|---|---|
| Adkins, McIntyre & Schrag (2002), *Science* 298, 1769–1773 | salty, stratified glacial deep ocean | repo |
| Ferrari et al. (2014), *PNAS* | Antarctic sea ice sets the glacial AMOC depth | verify |
| Jansen & Nadeau (2016), *J. Phys. Oceanogr.* 46, 3455–3470 | Southern Ocean buoyancy loss and the deep circulation | repo |
| Jansen (2017), *PNAS* | glacial circulation and stratification from reduced atmospheric temperature | verify |
| Marzocchi & Jansen (2017, 2019) | glacial AMOC in coupled models; carbon and sea ice | verify |
| Chang & Jansen (2022), *J. Climate* 35, 4535–4549 | salinity change driven by Antarctic sea-ice formation sets the long-term AMOC response | abstract |

## How the project relates to this literature

- The constant-K wind transect confirms the wind part of Buizert & Schmittner (2015) in an
  idealized D-O model; it is expected from §1.
- The reduction of wind leverage by eddy compensation (3.4× [3.1–3.7]) carries the modern-climate
  result of §2 (Gent 2016) into the D-O pacing problem; no earlier study of that was found.
- The seesaw null test (§4) asks whether the Antarctic–interstadial correlation that motivates
  the hypothesis requires Southern Ocean control at all: with a passive southern reservoir the
  correlation is +0.20 [+0.15, +0.25] (−6.5 °C) and +0.19 [+0.16, +0.22] (−7 °C), positive in
  all 20 realisations, so the correlation alone is not evidence of Southern Ocean control.
- Buizert & Schmittner's hypothesis is primarily about Southern Ocean warming and sea ice
  (buoyancy forcing, §5) as well as winds; the project tests the wind and eddy part.
