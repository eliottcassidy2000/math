# Weighted Ferrers frontier: exact rational shell entropy and the continuum boundary correction (190)

Manifest only: 000190-one-relator-membership-undecidable, tree 292a6b649c889fbbd1fe98965b5b9ccc5b13bb2f. Independent geometry, extending [189](https://github.com/eliottcassidy2000/math/commit/4d8c13aa74fbae1b98339d960c1224481b002459). This connects the user's staircase Young diagram, Gauss-type lattice counting, and discrete/continuous distinction with an exact energy tariff and rational resonance theorem.

Let a,b>0, and minimize T_(a,b)(A)=sum_(i,j in lambda)(ai+bj) over Ferrers diagrams with A cells, indexed i,j>=1. The minimizing diagrams are exactly the A cheapest lattice cells, with arbitrary choice within the last tied line. Then for all fixed a,b>0, as A→infinity,
    T_(a,b)(A) = (2/3)sqrt(2ab) A^(3/2) + (a+b) A/2 + O_(a,b)(sqrt A).
The leading term is the continuous weighted triangle energy; the second term is the exact square-cell boundary shift, independent of whether the slope is rational or irrational.

## Elementary geometric proof
Associate each selected lattice cell (i,j) with its unit square [i-1,i]×[j-1,j] in the positive real quadrant. The union U has area A. The integrated affine cost f(x,y)=a x+b y over that square is ai+bj-(a+b)/2. Therefore the discrete objective equals int_U f+(a+b)A/2.

Among measurable regions of area A in the quadrant, the triangle V={f<=t*}, t*=sqrt(2ab A), minimizes int f; comparison of f-t* on U\V and V\U proves this directly. Its integral is t*³/(3ab)=(2/3)sqrt(2ab) A^(3/2).

Conversely let T be the threshold cost of the Ath lattice cell. Every cell whose cost is <T is selected, and no selected cost exceeds T. Thus {f<T-(a+b)} is contained in U and U is contained in {f<=T}. Since area U=A, one has T-(a+b)<=t*<=T. The symmetric difference of U,V lies in the strip T-(a+b)<=f<=T, whose area is O_(a,b)(sqrt A). On the strip, |f-t*|<=a+b. Since both regions have equal area, subtracting the threshold constant gives int_U f-int_V f=O_(a,b)(sqrt A). The lower and upper bounds agree through order A. No lattice-point error conjecture is used.

This is a precise staircase-versus-chord bookkeeping principle: the continuum line is correct at leading order, but individual cell centering contributes a universal order-A correction before the genuine boundary discrepancy.

## Exact rational resonance
If a/b irrational, distinct cells never have equal cost: a(i-i')=b(j'-j) implies i=i',j=j', so the optimizer is unique at EVERY area. If a/b rational, rescale to coprime positive integers a,b. A threshold line ai+bj=T contains r_T positive integer sites forming a single arithmetic progression with step (b,-a), and
    r_T=T/(ab)+O_(a,b)(1).
This follows by selecting the allowed congruence i modulo b in 1<=i<(T/a). If k of these sites are needed after filling all cheaper cells, exactly binom(r_T,k) minimizing Ferrers diagrams occur: each tied site is incomparable under the coordinatewise downset order, and all its strict predecessors have lower cost. Thus irrational slope yields complete rigidity, rational slope yields an optional-shell bit bank of literal binomial cardinality. When k/r_T→rho in (0,1),
    log count = r_T H(rho) - (1/2)log r_T + O(1),
with natural entropy H and the usual Stirling correction. Here r_T~sqrt(2A/(ab)). The leading energy asymptotic is the same smooth expression on either side of this rational/irrational distinction; it is the exact maximizing symmetry and counting, not the leading energy, that changes discontinuously.

Roots: [centered Ferrers table splice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/centered-splice-with-ferrers-table-overlap.md), [Erdos25 Ferrers strips sharp loglog distortion](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erdos25-ferrers-strips-sharp-loglog-distortion.md), [CRT opposite-pair Ferrers diagrams](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-opposite-pair-partitions-force-signed-ferrers-diagrams.md). Peer third-moment carpet resonance likewise has the same smooth or low-order register while rational arithmetic aliases create finite named fibers. This is an exact weighted staircase theorem, not a proof of a circle-discrepancy conjecture or prime adjacency.
