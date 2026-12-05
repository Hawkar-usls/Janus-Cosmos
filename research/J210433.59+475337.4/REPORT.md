# AllWISE J210433.59+475337.4 — archival assessment
Date: 2026-12-05 UTC / 2026-12-06 Kyiv. Alexander Agapov, JANUS project. Preliminary reproducible archival assessment; no claim of discovery, naming, or artificial origin.

## Summary
A color-ranking experiment returned the source as rank 1 of 48 quality-selected entries from 22,028 catalogue entries in six cones. This was reproduced from the original tables; score is (W2−W3 + W2−W4)/2 = 5.889 mag, not an anomaly probability. Rank 2 has score 5.821; the difference 0.068 is smaller than the approximate 0.215 mag propagated independent statistical uncertainty. This sample is not a representative all-sky population.

**Prior classification found:** Marton et al. (2019), VizieR II/360/catalog, exact same AllWISE designation and Gaia source ID. LY=0.97260 ± 0.01071; LE=0.01560, LEG=0.01180, LMS=0.00000; SY=0.92840 ± 0.03551 (classification without W3/W4); R=0.392 (model estimate of reliability of W3/W4 detections). These are catalogue model outputs, not spectroscopic confirmation or calibrated physical posterior probabilities for this investigation. The object is a previously published YSO candidate, not a newly discovered object. Natural explanation is strongly favored for follow-up; no evidence supporting artificial origin.

## Identifiers and measurements
ICRS/J2000 AllWISE RA=316.1399779 deg, Dec=+47.8937395 deg; Galactic l≈88.836, b=+0.621061 deg.
Gaia DR3 2165426750054773888: RA=316.13986121615255, Dec=47.89364887511939 (epoch 2016.0), parallax 1.1062032454 ± 0.119163774 mas, pmRA=+1.398194513 mas/yr, pmDec=+0.523358731 mas/yr, RUWE=1.0026864, G=18.340393, BP=19.544285, RP=17.308079. Naive inverse parallax 904 pc, not a distance posterior. AllWISE-Gaia positional separation 0.431 arcsec (unpropagated), 0.438 arcsec at approximate 2010.46 epoch (linear proper motion only).
2MASS J21043356+4753372 (1999-06-09): J=15.838±0.077, H=15.075±0.091, Ks=14.919±0.146 mag; ph_qual=AAB, cc_flg=000. Gaia propagated to 1999.438 vs 2MASS separation ≈0.086 arcsec, neglecting annual parallax; strong positional association, not proof all MIR emission is stellar.

| Band | Vega mag | sigma mag | SNR | single-frame detections/coverage (SNR>3) | reduced profile-fit chi-square |
|---|---:|---:|---:|---:|---:|
| W1 |14.794|0.049|22.4|52/52|2.199|
| W2 |15.504|0.106|10.2|15/52|1.114|
| W3 |10.879|0.119|9.1|19/33|1.148|
| W4 |8.351|0.193|5.6|1/33|1.079|
Nominal Vega zero points 306.68/170.66/29.045/8.2839 Jy yield 0.371±0.017, 0.107±0.010, 1.293±0.142, 3.783±0.672 mJy, respectively (statistical errors only; color corrections and calibration systematics omitted). W1−W2=−0.710±0.117, W2−W3=4.625±0.159, W2−W4=7.153±0.220, W3−W4=2.528±0.227, approximate independent magnitude errors.
AllWISE nb=3, na=1, cc_flags=0000, ext_flg=0, ph_qual=AABB, moon_lev=0000, var_flg=nnnn. nb>1 indicates joint profile fitting/deblending; cc_flags alone does not reject confusion. The low W4 single-frame detection rate is not by itself a rejection of coadded flux.
Within 60 arcsec: 27 AllWISE entries, 52 2MASS entries; within 30 arcsec Gaia query returns 27 entries (including target); nearest other Gaia entry ≈6.39 arcsec. Five other AllWISE entries within 20 arcsec, at 11.09, 13.25, 15.22, 18.34, 19.91 arcsec. Neighbor at 18.34 arcsec is brighter than target at W3 and W4 (10.725 and 8.147 mag).

## Image diagnostics
IRSA SIA v1 metadata returned two Atlas tiles; direct cutouts and anonymous NASA public S3 pixel subsets yielded seven WCS-validated FITS cutouts. No resampling of S3 subsets. Both tiles overlap and do not constitute independent observations. Pixel scale 1.375 arcsec, 101x101 or 101x97 pixels; target lies within each. Positive background-subtracted aperture moment (median 25–50 arcsec annulus, radius 8 arcsec for W1–W3, 14 arcsec for W4; not PSF/deblend fit) offsets relative to AllWISE coordinate:
| Band | 3172p484_ac51 | 3149p484_ac51 |
|---|---:|---:|
| W1 |1.516 arcsec|unavailable (edge overlap)|
| W2 |3.147|3.330|
| W3 |0.374|0.257|
| W4 |2.215|2.446|
W3/W4 images visually show extended structured emission rather than an isolated compact point against a flat background. Aperture centroid proximity alone cannot assign flux to Gaia star. No formal PSF fitting, uncertainty map propagation, dust subtraction, spectroscopic confirmation, photospheric SED fit, or independent high-resolution MIR measurement was performed. No claim of a physical excess attributable to a single object.

## Prior work and limitations
Harvard SIMBAD TAP query within 30 arcsec returned header only; Strasbourg failed (404). Harvard mirror is incomplete after 2026-10-14 per CDS service notice. Exact prior classification in Marton II/360 is decisive for prior identification despite empty SIMBAD. No comprehensive ADS positional literature census, spectral classification or full catalog of YSO observations was completed. One unrelated VizieR query returned an empty resource and cannot be interpreted as a scientific null. Latest ESA Gaia TAP run returned 503; earlier successful exact and neighboring Gaia results are preserved separately.
Recommendation: do not treat as a technosignature candidate; optional low-priority request for expert advice on the color-based pipeline and deblending in a crowded field. Improve screening with nb/na, local background, prior catalog crossmatches, uncertainty-aware ranks and matched control fields.

## Reproducibility
Original: https://github.com/Hawkar-usls/-Terminal-for-Janus/actions/runs/47575964479/artifacts/15955154526 — SHA256 5cbe0212ff665099e49d2f508b557911ffd112b4fe086e09617c2d21863a65fa.
Gaia/2MASS/WISE catalogue follow-up: https://github.com/Hawkar-usls/Janus-Cosmos/actions/runs/47579943718/artifacts/15957468020 — SHA256 7e99f31e4430bc7554359cf58df5157ca705b68957dbe0bd4c6c1b0225a0dd3a.
Seven FITS, plots, exact Marton row and query manifests: https://github.com/Hawkar-usls/Janus-Cosmos/actions/runs/47580322567/artifacts/15957722901 — SHA256 b9e2e93edc6ead90902a9651b74adc188f198973c66c1cb2685342e2fd9c3d7d. GitHub artifacts expire 2027-01-04 UTC and may require authentication. All data are public archive products; the workflow is in this branch.
References: Marton et al. 2019, MNRAS 487 2522, doi:10.1093/mnras/stz1301, https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=II/360; AllWISE Explanatory Supplement https://irsa.ipac.caltech.edu/data/WISE/docs/release/AllWISE/expsup/sec2_1a.html ; WISE calibration https://irsa.ipac.caltech.edu/data/WISE/docs/release/All-Sky/expsup/sec4_4h.html ; Project Hephaistos II doi:10.1093/mnras/stae1186 ; Archival diagnostics https://arxiv.org/abs/2607.03619. Acknowledgment: WISE is a joint project of UCLA and JPL/Caltech funded by NASA; data accessed through NASA/IPAC IRSA. AllWISE Atlas DOI 10.26131/IRSA153.
