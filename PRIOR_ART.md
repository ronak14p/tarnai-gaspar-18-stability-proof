# Prior art and search limits

The literature search on 12 December 2026 concerned the largest possible displacement of the 18-point packing under a small relaxation of the contact bound. The theorem concerns local stability. Its historical priority remains provisional.

## Queries and extent

| Source | Search terms or fields | Relevant outcome |
|---|---|---|
| [arXiv API](https://export.arxiv.org/api/query) | `all:Tammes AND (all:rigidity OR all:stability OR all:Danzer)`, then `all:"spherical codes" AND (all:rigidity OR all:stability)` | The latter gave arXiv:1102.5060 and 1711.06012. Checked the relevant theorem statements in the PDFs. |
| [OpenAlex](https://api.openalex.org/works) | search, 15 results per query | Found Cohn et al., rigidity of packings and work on other N. |
| [Crossref](https://api.crossref.org/works) | query.title, 12 results per query, plus DOI lookup for the 1983 paper | Found both general rigidity and stability articles. One 429 on the last title search succeeded on retry. |
| Public search | Tammes with 17 or 18 points, Danzerian rigidity, spherical code stability, local optimality, self-stress, displacement, quantitative jamming, sharp constants and Tarnai | Located the publisher abstract, Fowler–Guest–Tarnai §3(e), atlas and global histories. Further checks with the numerical values yielded no matching sharp formula. |

The five OpenAlex and Crossref queries were “Tammes spherical codes rigidity stability”, “Tammes Danzer 17 points sphere”, “Spherical code stability rigidity jamming”, “18 points sphere Tammes Tarnai rigidity” and “local stability spherical codes Tammes sharp constants”.

## Boundaries of the proposed contribution

1. The [1983 paper](https://doi.org/10.1017/S0305004100060485) is credited with improved packing and rigidity. Its publisher abstract and metadata were accessible. Its full text was not inspected. [Fowler, Guest and Tarnai](https://www3.eng.cam.ac.uk/~sdg13/preprint/danzer.pdf), §3(e), pp. 3250–3251, Fig. 5, explicitly discuss the 32-contact parent, half-turn packing, and a different mirror-symmetric intermediate arrangement. Their count zero for the half-turn packing and its reported 49°33′24.0″ are prior evidence. We use neither a degree-of-freedom count nor numerical local rigidity as a proof.
2. [Cohn et al.](https://arxiv.org/abs/1102.5060), Theorem 2.2, state the implication from infinitesimal jamming to jamming. [Böröczky and Glazyrin](https://arxiv.org/abs/1711.06012), Theorems 2–4, discuss stability under different hypotheses. These establish important qualitative and quantitative precedents. We make no claim to a first stability theorem in general.
3. H. Cohn, [Table of spherical codes, MIT DSpace](https://dspace.mit.edu/handle/1721.1/153543), [live N = 18 coordinates](https://spherical-codes.org/coordinates/3/18), supplies the seed and vertex order. [Kusner](https://wkusner.github.io/atlas/tammes/best-n18/) already shows a positive stress with two entries rounded to 0.003247 at pairs 4–17 and 7–9 in the atlas numbering. The stress pattern, symmetry and 34 edges are prior data. The use of a different orientation and numbering is immaterial.
4. The new candidate result gives an explicit isolating neighborhood, sharp first and second displacement coefficients, the actual extremizing branches over an entire positive tolerance interval, and a certified endpoint. The nontrivial issue is excluding all mixtures of contact slacks, handled by strict convexity after changing coordinates. A small stress alone would not imply this conclusion.
5. No claim improves the global angular interval in the [tracker](https://leapsinbounds.org/constants/tammes-18/). The tracker attributes its 50.21937° upper bound to K. Hashimoto. We report this as context without independently validating that global certificate.

The search cannot rule out alternate terminology, inaccessible papers, unindexed reports or simultaneous results.
