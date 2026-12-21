# TIC 27550937: publication check, 21 December 2026

**No earlier public attribution of the Sector 46 dip to (7) Iris found.** This update adds NASA SciX (formerly ADS) to the earlier survey. It supports proceeding with a case study. It cannot establish priority over every unpublished or unindexed analysis.

## NASA SciX

The public search interface reported the following results. Counts reflect the index on the search date.

| Query | Results |
|---|---|
| `full:"27550937"` | 0 |
| `full:"TESS" AND (full:"2459563.268" OR full:"2563.268" OR full:"27550937.01" OR full:"27550937")` | 0 |
| `(full:"211708181" OR full:"655674865665718656" OR full:"J08123368+1601239" OR full:"081233.6+160123") AND full:"TESS" year:2021-` | 0 |
| `full:"TESS" AND full:"Iris" AND (full:"upper buffer" OR full:"smear rows" OR full:"smear correction" OR full:"Sector 46") year:2021-` | 0 |
| `full:"TESS" AND full:"7 Iris" year:2021-` | 2: a Solar System ephemeris code and the IAU working definition of an exoplanet |
| `full:"TESS" AND (full:"27550916" OR full:"6860930" OR full:"7023421" OR full:"21183333") AND (full:"Iris" OR full:"smear" OR full:"asteroid") year:2021-` | 0 |
| `full:"TESS" AND full:"asteroid" AND (full:"smear rows" OR full:"upper buffer" OR full:"smear overcorrection" OR full:"smear contamination") year:2021-` | 1: CHEOPS observations of HD 139139 |
| `citations(doi:"10.3847/2515-5172/aec2b9") OR citations(doi:"10.3847/1538-3881/ae346a")` | 0; both cited works were indexed individually |

Positive control: searching `full:"TESS" AND full:"81720355"` recovered the expected [Cassese et al. paper](https://doi.org/10.3847/1538-3881/ae346a). This shows that the search can find an embedded TIC number in a relevant paper. Full-text coverage varies by publisher and format.

## Credit and limits

The [ExoFOP record](https://exofop.ipac.caltech.edu/tess/target.php?id=27550937) supplies the aliases and lists the event in February 2022. The [January 2022 Planet Hunters thread](https://www.zooniverse.org/projects/nora-dot-eisner/planet-hunters-tess/talk/2112/2327374?comment=3819828) already raised the detector explanation; one comment is deleted. The separate [Iris comment](https://www.zooniverse.org/projects/nora-dot-eisner/planet-hunters-tess/talk/2112/2332031?comment=3827114) explicitly concerned Sector 44. NASA documented [smear effects from Jupiter](https://ntrs.nasa.gov/citations/20210023885) and [Sector 46 issues](https://ntrs.nasa.gov/citations/20220002057). [McBee](https://doi.org/10.3847/2515-5172/aec2b9) supplied the parent search. The contribution under consideration is identifying Iris and measuring how the correction moved between the two columns and reproduced the apparent loss.

The exact identifier also returned no matches in arXiv metadata, OpenAlex, Zenodo, NASA NTRS with TESS, Crossref bibliographic search or DataCite. SIMBAD was unavailable; the aliases came from ExoFOP. Neither a negative search nor absence of citations establishes novelty. Repeat before submission.
