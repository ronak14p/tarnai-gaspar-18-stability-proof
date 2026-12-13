# Sharp Local Stability of the 18-Point Tarnai–Gáspár Spherical Packing

Ronak Patel · Avon Labs · December 13, 2026 · [v1.0.0](https://github.com/ronak14p/tarnai-gaspar-18-stability-proof/tree/v1.0.0)

[Read the preprint](tarnai-gaspar-18-local-stability.pdf) · [Manuscript source](MANUSCRIPT.md) · [Prior art and search limits](PRIOR_ART.md)

How far can the points move when the largest pairwise dot product may increase by ε? Within distance 0.002 after optimal rotation and relabeling, the paper determines the maximum displacement for 0 < ε ≤ 10⁻⁷. At the maximum, 33 contacts attain the relaxed bound. The remaining contact is {0,8} or {1,11}. A half-turn exchanges the two possibilities.

The theorem concerns local stability. Global Tammes optimality remains open. Priority is provisional because the search covered only the abstract and metadata of the 1983 paper.

## Replay the arithmetic checks

Run these commands from a writable copy of the repository with Python 3.9 or later and GNU sha256sum. The checks use only the standard library and run offline.

```sh
sha256sum -c SHA256SUMS.txt
python3 -I -B verify_certificate.py
python3 -I -B crosscheck.py
python3 -I -B negative_controls.py
```

Each program exits zero on success. [REPLAY.txt](REPLAY.txt) records the expected output in command order for the three Python programs. The manifest covers every repository file except itself.

- [certificate.json](certificate.json) gives a rational center and cosine with denominator 10⁴², zero-based contact indices and exact decimal bounds. Section 2 defines the reference packing as the unique nearby root.
- [verify_certificate.py](verify_certificate.py) rebuilds the 55 × 55 matrix, checks its approximate inverse with an integer residual, and encloses all 34 responses, the two leading coefficients and the endpoint using interval arithmetic. It also accepts a certificate path as its sole argument.
- [crosscheck.py](crosscheck.py) solves 34 separate contact-deletion systems, checks the scalar inequalities and compares all 324 Gram entries with [Henry Cohn’s published coordinates](https://spherical-codes.org/coordinates/3/18), included verbatim in [sources/code18](sources/code18). This calculation shares the analytical inverse bounds with the main proof.
- [negative_controls.py](negative_controls.py) creates six temporary mutations and confirms that the checker rejects each for the expected reason under Python’s `-O` flag.

The programs check finite computations. The contraction, alignment and convexity arguments appear in the manuscript and require mathematical review.

## Authorship and license

OpenAI Codex conducted the literature searches, developed the argument, implemented the software and prepared the manuscript. Gemini independently reviewed the argument and computations. This cross-family AI verification does not constitute journal peer review.

© 2026 Ronak Patel. The original manuscript, figures, certificate and code are licensed under [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/). See [LICENSE](LICENSE). The reference coordinates are credited to H. Cohn, [Table of spherical codes](https://dspace.mit.edu/handle/1721.1/153543).
