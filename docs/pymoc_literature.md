# Papers using or citing PyMOC

Compiled 21 Nov 2026 from OpenAlex (citations of the two PyMOC papers and a full-text
search for "PyMOC"), Semantic Scholar and the PyMOC documentation. OpenAlex lists 24
works citing Jansen & Nadeau (2019) and 27 citing Nadeau & Jansen (2020); entries
below are deduplicated, and peer-review comments/replies are left out.

"Use" means the paper runs the multi-column model. This is **confirmed** only where the
abstract or a code release says so. Only Kong & Jansen (2022) is a confirmed user; the
related papers of the PyMOC authors are listed separately.

## The PyMOC papers

| Paper | Notes |
|---|---|
| Jansen, M. F., & Nadeau, L.-P. (2019). A toy model for the response of the residual overturning circulation to surface warming. *J. Phys. Oceanogr.*, 49, 1249–1268. doi:10.1175/JPO-D-18-0187.1 | Origin of the model (basin column, SO mixed layer, residual overturning closures) |
| Nadeau, L.-P., & Jansen, M. F. (2020). Overturning circulation pathways in a two-basin ocean model. *J. Phys. Oceanogr.*, 50, 2105–2122. doi:10.1175/JPO-D-20-0034.1 | Two-basin extension (`twobasin_NadeauJansen.py` in the repo) |

## Confirmed users

| Paper | Evidence |
|---|---|
| Kong & Jansen (2022). Time-dependent response of the overturning circulation and pycnocline depth to Southern Ocean surface wind stress changes. *J. Phys. Oceanogr.*, 52(4). doi:10.1175/JPO-D-21-0214.1 | Abstract: "a multi-column model (PyMOC)"; code release is a PyMOC fork (Zenodo record 5519641, `hlkong/pymoc`) |

## Related work by the PyMOC authors (not PyMOC users)

Earlier versions of this file listed these as "probable users". Checked on 16 Dec 2026 against
their abstracts or descriptions, none of them runs PyMOC; they use other models of the same group.

| Paper | Model used | Basis |
|---|---|---|
| Chang, C.-Y., & Jansen, M. F. (2022). The time-dependent response of a two-basin ocean to a sudden surface temperature change. *J. Climate*, 35(14), 4535–4549. doi:10.1175/JCLI-D-21-0821.1 | two-basin ocean–sea-ice GCM | abstract ([NSF PAR](https://par.nsf.gov/biblio/10335124)) |
| Chang, C.-Y., & Jansen, M. F. (2025). Response of the Atlantic Meridional Overturning Circulation to a sudden surface warming and amplification of the hydrological cycle. *J. Climate*. doi:10.1175/JCLI-D-24-0563.1 | MITgcm | [MITgcm news item](https://mitgcm.org/2025/07/21/probing-possible-tipping-points/) |
| Nadeau, L.-P., Jansen, M. F., & Grégorio, S. (2025). A simple model for global temperature control on Dansgaard–Oeschger oscillations. *J. Climate*, 38(13), 3169–3184. doi:10.1175/JCLI-D-24-0298.1 — **directly relevant to D-O work** | three-box model (Octave; ported in `examples/simple_do_model.py`) and an idealized GCM | abstract |
| Tessier, J., Nadeau, L.-P., & Jansen, M. F. (2026). A zonally averaged model of the meridional overturning circulation. *J. Phys. Oceanogr.* doi:10.1175/JPO-D-25-0197.1 | new zonally averaged (2-D) model | title and an external audit; abstract not found, **not verified** |
| Grégorio, S., Lauderdale, J. M., Nadeau, L.-P., & Ferrari, R. (2026). Ocean carbon sequestration during glacial climates due to combined Antarctic sea ice expansion and ocean circulation change. *Science Advances*. doi:10.1126/sciadv.ady6777 | ocean GCM with carbon cycle and sea ice | [MIT news](https://news.mit.edu/2026/qa-how-ocean-carbon-sequestration-changes-under-different-glacial-conditions-1116); **not verified from the paper** |

## Other citing works (cite the theory/model; use not established)

| Year | Paper | Cites |
|---|---|---|
| 2019 | Thompson, Hines & Adkins. A Southern Ocean mechanism for the interhemispheric coupling and phasing of the bipolar seesaw. *J. Climate*. 10.1175/JCLI-D-18-0621.1 | JN19 |
| 2020 | Drake, Ferrari & Callies. Abyssal circulation driven by near-boundary mixing. *JPO*. 10.1175/JPO-D-19-0313.1 | JN19 |
| 2020 | Whitt & Jansen. Slower nutrient stream suppresses Subarctic Atlantic Ocean biological productivity in global warming. *PNAS*. 10.1073/pnas.2000851117 | JN19 |
| 2021 | Wilson, Thompson, Stewart & Sun. Bathymetric control of subpolar gyres and the overturning circulation in the Southern Ocean. *JPO*. 10.1175/JPO-D-21-0136.1 | JN19 |
| 2021 | Newsom, Thompson, Adkins & Galbraith. A hemispheric asymmetry in poleward ocean heat transport across climates. *EPSL*. 10.1016/j.epsl.2021.117033 | JN19 |
| 2021 | Rousselet, Cessi & Forget. Coupling of the mid-depth and abyssal components of the global overturning circulation. *Sci. Adv.* 10.1126/sciadv.abf5478 | NJ20 |
| 2021 | Wu, Reed, Wolfe, Marques et al. Coupled aqua and ridge planets in CESM. *JAMES*. 10.1029/2020MS002418 | NJ20 |
| 2021 | Zhu, Liu, Zhang & Wu. Global oceanic overturning circulation forced by greenhouse gases vs. ice sheets during the last deglaciation. *J. Climate*. 10.1175/JCLI-D-21-0125.1 | NJ20 |
| 2021 | Baker, Watson & Vallis. MOC in a multi-basin model. Part II. *JPO*. 10.1175/JPO-D-20-0121.1 | NJ20 |
| 2021 | Chang & Jansen. Distinct controls on the strength of the abyssal overturning circulation: channel versus basin dynamics. *JPO*. 10.1175/JPO-D-20-0316.1 | NJ20 |
| 2022 | Vettoretti, Ditlevsen, Jochum & Rasmussen. Atmospheric CO2 control of spontaneous millennial-scale ice age climate oscillations. *Nat. Geosci.* 10.1038/s41561-022-00920-7 | JN19 |
| 2022 | Bonan, Thompson, Newsom, Sun & Rugenstein. Transient and equilibrium responses of the AMOC to warming in coupled climate models. *J. Climate*. 10.1175/JCLI-D-21-0912.1 | both |
| 2022 | Rousselet & Cessi. Diabatic transformations along the global routes of the mid-depth MOC. *JPO*. 10.1175/JPO-D-21-0256.1 | NJ20 |
| 2022 | Pavia, Jones & Hines. Geometry of the MOC at the Last Glacial Maximum. *J. Climate*. 10.1175/JCLI-D-21-0671.1 | NJ20 |
| 2022 | Yang & Tziperman. The vertical middepth ocean density profile. *JPO*. 10.1175/JPO-D-21-0188.1 | NJ20 |
| 2022 | Reynard & Mashayek. Sensitivity of a sensitivity: control of ocean interior mixing on MOC sensitivity to forcing. *Research Square* (preprint). 10.21203/rs.3.rs-1273332/v1 | JN19 |
| 2023 | Fortin, Dufour, Merlis & Msadek. Geostrophic and mesoscale eddy contributions to the AMOC decline under CO2 increase (GFDL CM2-O). *J. Climate*. 10.1175/JCLI-D-22-0561.1 | JN19 |
| 2023 | Baker, Bell, Jackson, Renshaw et al. Overturning pathways control AMOC weakening in CMIP6 models. *GRL*. 10.1029/2023GL103381 | NJ20 |
| 2023 | Baker, Renshaw, Jackson, Dubois et al. South Atlantic overturning and heat transport variations. *State of the Planet*. 10.5194/sp-1-osr7-4-2023 | NJ20 |
| 2023 | Schmidgall, Si, Stewart, Thompson & Hogg. Dynamical controls on bottom water transport across the ACC. *JPO*. 10.1175/JPO-D-22-0113.1 | NJ20 |
| 2024 | Pasquier, Holzer & Chamberlain. The biological and preformed carbon pumps in perpetually slower and warmer oceans. *Biogeosciences*. 10.5194/bg-21-3373-2024 | JN19 |
| 2024 | Nayak, Bonan, Newsom & Thompson. Controls on the strength and structure of the AMOC in climate models. *GRL*. 10.1029/2024GL109055 | NJ20 |
| 2024 | Monkman & Jansen. The effect of Southern Ocean topography on the global MOC and abyssal water mass distribution. *JPO*. 10.1175/JPO-D-23-0253.1 | NJ20 |
| 2024 | Zhang, Linz, Sun & Thompson. Constraining ocean mixing rates and overturning from age tracers. *JPO*. 10.1175/JPO-D-23-0162.1 | NJ20 |
| 2025 | Baker, Bell, Jackson, Vallis et al. Continued Atlantic overturning circulation even under climate extremes. *Nature*. 10.1038/s41586-024-08544-0 | NJ20 |
| 2025 | Roquet, Bell, De Boer, Ferreira et al. Controls of the global overturning circulation of the ocean. *npj Clim. Atmos. Sci.* 10.1038/s41612-025-01185-8 | NJ20 |
| 2025 | Song, Latif, Park & Zhang. Southern Ocean influence on the AMOC across climate states. *Nat. Commun.* 10.1038/s41467-025-64268-3 | NJ20 |
| 2025 | Melcher, Halkjær, Ditlevsen, Langen et al. A novel conceptual model for Dansgaard–Oeschger event dynamics based on ice-core data. *Clim. Past*, 21, 115. 10.5194/cp-21-115-2025 | NJ20 |
| 2025 | Peterson & Callies. Connecting the local response to abyssal mixing to the basin-scale circulation. *JPO*. 10.1175/JPO-D-25-0159.1 | JN19 |
| 2025 | Vanderborght & Dijkstra. A reduced-dimensional model for the interhemispheric geostrophic MOC. *JPO* (arXiv:2510.19454) | both |
| 2026 | Baker, Bell, Jackson & Vallis. Present-day ocean circulation constrains divergent overturning futures. *Research Square* (preprint). 10.21203/rs.3.rs-11045613/v1 | NJ20 |

Theses citing JN19: Drake (2021, WHOI/MIT), Fortin (2021), Rogers (2025, WHOI/MIT), Hope (2020, U. Maryland), Spratt (2020, eScholarship).

## Caveats

- Citation databases miss some works, and papers that use PyMOC without citing these two
  papers are not found this way. Google Scholar "cited by" may list more.
- The Semantic Scholar full-text snippet search and the Zenodo search failed (rate limit),
  so code releases other than `hlkong/pymoc` were not searched.
- "PyMOC: Multi-Order Coverage map module for Python" (Bell 2017) is an unrelated
  astronomy package with the same name.
