# Sharp Local Stability of the 18-Point Tarnai–Gáspár Spherical Packing

Ronak Patel   ·   Avon Labs   ·   December 13, 2026   ·   [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

How far can a rigid spherical packing move if we relax its minimum separation a little? For the classical 18-point packing, we determine the worst displacement for a whole interval of relaxations. Exactly one contact opens. Its two possible locations are exchanged by a half-turn.

### Theorem 1  ·  The local displacement law

Let X be the 18 unit vectors in three dimensions defined in §2, with largest pairwise dot product c ≈ 0.648695832223116529. For configurations Z of 18 unit vectors put

> m(Z) = max over i < j of zᵢ · zⱼ,  
> d(Z) = min over rotations R ∈ SO(3) and permutations π of √(Σᵢ ‖R z<sub>π(i)</sub> − xᵢ‖²).

The norm sums squares over all points and coordinates before taking one square root. Let D(ε) be the maximum d(Z) subject to m(Z) ≤ c + ε and d(Z) ≤ 0.002. Then D(0) = 0. For **0 < ε ≤ 10⁻⁷** there is a unique maximizing configuration up to rotation and relabeling. After alignment, exactly 33 of the 34 original contacts have dot product c + ε. The exception is **{0,8} or {1,11}** in the certificate numbering. The unique small solution of either system in §4 gives D(ε) exactly. Moreover,

> D(ε) = K ε + L ε² + O(ε³) as ε decreases to zero,  
> 1092.527371390 < K < 1092.527371391,  
> 27540348.81 < L < 27540348.83.

At ε = 10⁻⁷, D(ε) lies strictly between 0.0001095295379223787731 and 0.0001095295379223787732. No global optimality assumption enters the result.

![Orthographic contact graph and projected velocity](figures/contacts.png)

**Figure 1.** View down the half-turn axis. Dashed arcs lie behind the sphere. Orange marks the possible exceptions in A and the selected one in B. Arrows show front-side tangent velocities scaled by 0.00055 for visibility. They illustrate derivatives only.

<!-- page -->

## 1   What the bound adds

The Tammes problem maximizes the least angle between points on the unit sphere. Here the reference packing is fixed. We ask for the largest movement compatible with a specified loss, measured in cosine units. Minimizing over rotations removes rigid motion. Minimizing over labels makes the answer intrinsic to the point set.

| Closest work | Result and boundary of the comparison |
|---|---|
| Tarnai & Gáspár [1] | Improved the 18-circle packing and analyzed rigidity as additional contacts form. We take this packing and its rigidity as prior work. |
| Fowler, Guest & Tarnai [2], §3(e), Fig. 5 | The 32-edge parent has two Danzerian freedoms by count. The half-turn arrangement has count zero and reported angle 49°33′24.0″. This is the closest symmetry analysis. |
| Cohn et al. [3], Thm. 2.2 | Infinitesimal jamming implies jamming. This gives qualitative isolation, without an optimal displacement function. |
| Böröczky & Glazyrin [4], Thms. 2–4 | Stability for Delsarte-tight codes, with linear estimates for the E₈ and Leech cases. Their hypotheses, metric and examples differ. |
| Cohn [5] and Kusner [6] | The table quotes cosine 0.648695832224 rounded upward. The atlas gives 34 contacts, one stress dimension, and two weights near 0.003247 at numerical precision. |
| Global bounds [7] | The surveyed tracker lists approximately 49.5566547684° from the construction and 50.21937° as an upper bound. We improve neither global endpoint. |

### Why two contacts dominate

A positive equilibrium stress measures the cost of opening a contact. Moving the points also depends on the inverse of the contact equations. Thus small weight alone does not establish which movement is largest. We compute all responses and show that their strict separation persists under the nonlinear sphere constraints. The convexity argument in §4 rules out improving the result by sharing the opening among several contacts.

![First-order response norms](figures/responses.png)

**Figure 2.** Each bar gives the norm of the aligned velocity with all but one contact advancing at unit dot-product rate. The largest response exceeds every other distinct response by a factor greater than 8.8.

<!-- page -->

## 2   The exact configuration

Indices start at zero. The accompanying `certificate.json` gives 18 triples Y and a scalar c₀ as integers divided by 10⁴². Its sorted contact set E is reproduced below by listing the larger neighbors of each smaller index. Blank rows are omitted.

> 0 → 1, 3, 8, 11, 13      ·      1 → 8, 9, 11, 16      ·      2 → 8, 14, 16, 17  
> 3 → 8, 10, 14      ·      4 → 5, 10, 14, 17      ·      5 → 7, 12, 15  
> 6 → 11, 12, 13, 15      ·      7 → 9, 16, 17      ·      9 → 11, 12      ·      10 → 13, 15

For any array P of 18 vectors define the square linear map A(P) on (u,t) in dimension 55 by its three row blocks, with the last block indexed by E.

> A(P)(u,t) = ( (pᵢ · uᵢ)ᵢ,   Σᵢ pᵢ × uᵢ,   (pᵢ · uⱼ + pⱼ · uᵢ − t)ᵢⱼ ).  
> H(u) = ( (‖uᵢ‖²/2)ᵢ,   0₃,   (uᵢ · uⱼ)ᵢⱼ ).

All vector norms are Euclidean. Matrix estimates use the Frobenius norm unless marked as operator bounds. The triangle and Cauchy inequalities give ‖H(u)‖ ≤ ‖u‖² by summing over all pairs. Polarization gives bilinear norm at most one by first taking unit inputs. Thus ‖DH(u)‖ as an operator is at most 2‖u‖. Also ‖A(P) − A(Y)‖ ≤ 5‖P − Y‖ by counting each entry once in the first block, twice in the second and at most 17 times in the last.

### A root isolated by rational arithmetic

Put f = (((‖yᵢ‖² − 1)/2)ᵢ, 0₃, (yᵢ · yⱼ − c₀)ᵢⱼ). The checker constructs a rational matrix M and verifies ‖f‖ < 10⁻⁴⁰, ‖A(Y)M − I‖ < 10⁻⁴⁰, ‖M‖ < 24.9 and final row norm below 0.39. The Neumann series gives ‖A(Y)⁻¹‖ < 25. Hence

> (u,t) ↦ −A(Y)⁻¹(f + H(u))

maps the closed ball of radius 10⁻³⁷ into itself and has Lipschitz constant at most 50 × 10⁻³⁷. Define (X,c) = (Y + u,c₀ + t) at its unique fixed point. Thus X consists of unit vectors with common edge product c. Exact checks at Y give all nonedge products below 0.6369 and ‖YᵀY − 6I‖ < 1/2. At X the corresponding bounds are 0.637 and 1, and 0.648 < c < 0.649. Finally ‖A(X)M − I‖ < 2 × 10⁻³⁵, so B = A(X)⁻¹ satisfies ‖B − M‖ < 10⁻³², ‖B‖ < 25 and final row norm below 0.4.

**Identification.** The 324 Gram entries of Y differ from the corresponding products of the archived input decimals [5] by less than 4 × 10⁻¹⁶. The theorem refers to the isolated root just defined. It does not require uniqueness of an embedding far from Y.

<!-- page -->

## 3   From feasible motions to a simplex

The half-turn about the third axis sends Y to itself under the permutation

> (0 1)(2 6)(3 9)(4 5)(7 10)(8 11)(12 14)(13 16)(15 17).

It preserves E, so uniqueness in §2 gives the same symmetry at X. The checker enumerates graph automorphisms by extending partial bijections that preserve degrees and all assigned adjacencies. Only the identity and this permutation survive.

### Removing rotations and labels

After optimal alignment write Z = X + u. Stationarity under rotation gives Σᵢ xᵢ × uᵢ = 0. Conversely this condition with ‖u‖ ≤ 0.002 makes XᵀZ symmetric positive definite, since XᵀX has eigenvalues above 5 and ‖Xᵀu‖ ≤ √18 ‖u‖. The identity then uniquely maximizes the alignment trace, by diagonalizing XᵀZ. Two labelings within this radius must differ by a graph automorphism. For unit vectors, each dot product changes by at most 0.004 per alignment, hence by at most 0.008 between two labelings by the triangle inequality, whereas the edge-to-nonedge gap exceeds 0.011. Both automorphisms are realized by rotations. In fact, XᵀZ ≻ 0 makes R = I optimal over all of O(3), and X is chiral because it spans three dimensions and both automorphisms act by proper rotations. Thus the aligned norm equals d, and nonedges are always strictly feasible here.

### Weighted slack coordinates

Write (Q(u),q(u)) = −BH(u). For each edge e let (aₑ,wₑ) = −B bₑ where bₑ is its coordinate vector in the final block. The checker proves 0.003 < wₑ < 0.05 and ‖vₑ‖ < 1100 for vₑ = aₑ/wₑ. These weights sum to one since A(X)(0,1) is minus the sum of the bₑ. For sₑ = c + ε − zᵢ · zⱼ ≥ 0 the exact equations are

> (u,ε) = (Q(u),q(u)) + Σₑ sₑ (aₑ,wₑ).

Let τ = ε − q(u) = Σₑ sₑwₑ. When τ > 0, v = Σₑ (sₑwₑ/τ) vₑ belongs to the simplex V spanned by the 34 responses. The 34 vertices are affinely independent because (vₑ,1) are scaled columns of an invertible matrix. When τ = 0 every slack vanishes and any v in V works in the following equation.

> u = εv + Gᵥ(u),     Gᵥ(u) = Q(u) − v q(u).                         (1)

Uniformly, ‖Gᵥ(u)‖ ≤ 465‖u‖² and |q(u)| ≤ 0.4‖u‖², with derivative bounds 930‖u‖ and 0.8‖u‖. At ε = 0 equation (1) forces u = 0 since 465 × 0.002 < 1. This proves isolation even when all inequalities are allowed to vary.

<!-- page -->

## 4   The extremal branches

For 0 < ε ≤ 10⁻⁷ set r = 1200ε. Equation (1) maps the radius-r ball into itself since 1100ε + 465r² < r. Its Lipschitz constant is below 0.112. There is no other solution of norm at most 0.002. Indeed 1100ε + 465t² − t is negative at both r and 0.002, hence throughout that interval by convexity. For the unique small solution u(v), τ ≥ ε − 0.4r² > 0.942ε. Conversely given barycentric coordinates λₑ of v, taking sₑ = τλₑ/wₑ recovers the full equations of §3, so this parametrizes exactly the aligned feasible configurations.

### Strict convexity despite the nonlinear constraints

Along any nonconstant segment v(t) in V with velocity h, write primes for derivatives in t. Analytic dependence follows from the implicit function theorem since the operator norm of DGᵥ is below 0.112. Differentiating (1) twice gives

> (I − DGᵥ)u′ = τh,  
> (I − DGᵥ)u″ = 2Gᵥ(u′) − 2h Dq(u)[u′].

Here DGᵥ is evaluated at u. In particular u′ ≠ 0 and ‖h‖ ≤ 1.112‖u′‖/(0.942ε). Consequently

> ‖u″‖ ≤ (930 + 1.6 × 1200 × 1.112/0.942) ‖u′‖² / 0.888  
>     < 3600 ‖u′‖².

The second derivative of ‖u‖²/2 is at least (1 − 3600r)‖u′‖² > 0. Every maximizer is therefore a simplex vertex. Indeed, strict convexity along every nontrivial segment excludes each nonvertex by comparing it with the two endpoints.

### Comparing vertices and attaining the bound

At each vertex, ‖u/ε − vₑ‖ ≤ 465r²/ε < 67. For e = {0,8} and {1,11} the checker gives ‖vₑ‖ > 1092. All other norms are below 124. The half-turn, together with its permutation, preserves the equations and interchanges the two winning solutions, so their distances coincide. Each has just its indexed slack positive. Thus for either winning vertex v, **D(ε) = ‖u(v)‖**. Equivalently solve the 18 unit equations, three alignment equations and 33 equalities other than e inside the radius-r ball. Equation (1) follows even for a signed omitted slack, proving uniqueness there.

Analytic expansion gives u = εv + ε²Gᵥ(v) + O(ε³). Hence K = ‖v‖ and L = v · Gᵥ(v)/K. The exact enclosures in §5 complete the proof. In particular, any smaller leading coefficient fails on the maximizing branch itself.

<!-- page -->

## 5   Verification and scope

**Arithmetic.** The standard-library checker builds M by truncated elimination, then tests its residual exactly with integers. It encloses every entry of B using §2. Subsequent interval operations use denominator 10³⁶ with integer floor and ceiling, four endpoint products, positive reciprocals and integer square roots. The bounds below are rounded outwards. The analytical contraction, alignment and convexity arguments remain subject to mathematical review.

| Quantity | Certified enclosure or test |
|---|---|
| Weak weight, either edge | (0.0032474905365, 0.0032474905366) |
| K | (1092.5273713901482, 1092.5273713901483) |
| L | (27540348.819384558, 27540348.819384559) |
| Other edges | 32 weights above 0.02 and 32 response norms below 124 |
| Endpoint | After 18 midpoint iterations from zero, the interval residual norm is below 10⁻²⁷. The iterate is inside the ball. Contraction bounds its error by 10⁻²⁷/0.888 < 2 × 10⁻²⁷. |

**Second calculation.** A separate program solves all 34 systems with one contact deleted. For each trial velocity U the norm is below 1100 and the kept residual at Y is below 10⁻¹⁶. At X it is below 2 × 10⁻¹⁶ by §2. Add a signed slack b on the omitted row to cancel that residual component. Applying B gives |1 − bwₑ| ≤ 0.4 × 2 × 10⁻¹⁶ and ‖U − baₑ‖ ≤ 25 × 2 × 10⁻¹⁶. Thus ‖U − vₑ‖ < 10⁻¹³. This cross-check uses the same inverse norm estimates. Six mutated inputs test rejection.

**Scope.** The result is local in a specified metric. Global Tammes optimality and a maximal validity radius remain open here. Searches identified no prior sharp law of this form. Priority remains provisional because only the abstract and metadata of [1] were inspected.

**AI assistance.** OpenAI Codex conducted the searches, developed the argument, wrote the software and prepared the manuscript. Gemini independently reviewed the proof and computations. This cross-family AI verification does not constitute journal peer review.

**Proof repository · v1.0.0**   [https://github.com/ronak14p/tarnai-gaspar-18-stability-proof](https://github.com/ronak14p/tarnai-gaspar-18-stability-proof)

### References

[1] T. Tarnai & Zs. Gáspár. Improved packing of equal circles on a sphere and rigidity of its graph. *Math. Proc. Cambridge Philos. Soc.* 93 (1983), 191–218. [10.1017/S0305004100060485](https://doi.org/10.1017/S0305004100060485).

[2] P. W. Fowler, S. D. Guest & T. Tarnai. A symmetry treatment of Danzerian rigidity for circle packing. *Proc. R. Soc. A* 464 (2008), 3237–3254. [10.1098/rspa.2008.0164](https://doi.org/10.1098/rspa.2008.0164).

[3] H. Cohn, Y. Jiao, A. Kumar & S. Torquato. Rigidity of spherical codes. *Geom. Topol.* 15 (2011), 2235–2273. [10.2140/gt.2011.15.2235](https://doi.org/10.2140/gt.2011.15.2235) · [arXiv:1102.5060](https://arxiv.org/abs/1102.5060).

[4] K. J. Böröczky & A. Glazyrin. Stability of optimal spherical codes. [10.1007/s00605-024-02021-6](https://doi.org/10.1007/s00605-024-02021-6) · [arXiv:1711.06012](https://arxiv.org/abs/1711.06012).

[5] H. Cohn. [Table of spherical codes, MIT DSpace](https://dspace.mit.edu/handle/1721.1/153543) · [3D, N = 18 data](https://spherical-codes.org/coordinates/3/18).

[6] W. Kusner. [Tammes, N = 18](https://wkusner.github.io/atlas/tammes/best-n18/).

[7] [Leaps in Bounds, T(18)](https://leapsinbounds.org/constants/tammes-18/). Web sources consulted 12 December 2026.
