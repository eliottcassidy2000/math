# Optimal noisy tournament observer checks at minimum possible arity
2026-12-24 · lagrange

The [higher-arity blind banks](https://github.com/eliottcassidy2000/math/commit/c767913a19ff6c71742dd7f3f2da767924d8280e) admit an optimal noisy decoder **without increasing the arity of any check**. For \(p+1\) banks and blind order \(r\), put \(d=p+1-r\). One can correct \(e\) arbitrary wrong replies and \(s\) erasures from \(d+2e+s\) fixed checks when \(d+2e+s\le p+1\), each involving exactly \(r+1\) banks, the minimum possible. No scheme, even adaptive, can improve that check count. At \(p=5,r=3\), five checks suffice for one wrong answer while each still reads only four of the six banks, not all six.

## The dual and its minimum support

Placements modulo simultaneous translations form the quotient by the extended evaluation code of degree \(<r\). The invariant linear checks are the extended evaluation vectors of polynomials of degree \(<d\), evaluating at infinity by the leading coefficient in the declared degree \(d-1\). Indeed the product of an input polynomial of degree \(<r\) and a check polynomial of degree \(<d\) has degree at most \(p-1\). Its sum over the finite field is minus its coefficient of \(X^{p-1}\), canceled by the infinity evaluation product. The check space has dimension \(d\), hence is the full annihilator.

View a check polynomial as a homogeneous binary form of degree \(d-1\). A nonzero check can vanish at most at \(d-1\) projective points, giving minimum support \(r+1\). A product of \(d-1\) distinct rational projective linear factors reaches exactly that support. The problem is to choose a whole full-rank error-correcting bank from **only** these split forms.

## A nonsplit projective rotation gives the entire bank

Identify \(\mathbb F_p^2\) with \(\mathbb F_{p^2}\). Let \(T\) be multiplication by a generator of the multiplicative group and choose one representative vector \(v\) per projective point. The induced action of \(T\) is a cycle of length \(p+1\) on the projective points. Put
\[
        f_v(X)=\prod_{i=0}^{d-2}\det(X,T^iv).
\]
Its \(d-1\) roots are consecutive distinct projective points on this cycle. Thus every \(f_v\) is a minimum-support check.

Over \(\mathbb F_{p^2}\), diagonalize \(T\) with eigenvalues \(\mu,\nu\); their ratio \(\lambda=\mu/\nu\) has order \(p+1\). Writing \(l=d-1\), the coefficient of \(X_1^{l-j}X_2^j\) in this eigenbasis is, up to a nonzero factor independent of \(v\),
\[
  (-1)^j v_1^j v_2^{l-j}\, e_j(1,\lambda,\ldots,\lambda^{l-1}).
\]
The elementary symmetric factor is \(\lambda^{j(j-1)/2}\prod_{i=1}^j(1-\lambda^{l-j+i})/(1-\lambda^i)\), obtained by expanding the geometric product (or its elementary recursion), and never vanishes since all powers involved are strictly below \(p+1\). Thus the coefficient vectors are an invertible linear image of the degree-\(l\) projective Veronese evaluations on \(v\). Any \(d=l+1\) such vectors are independent by the projective Vandermonde determinant, also over \(\mathbb F_p\).

Choose any \(d+2e+s\) checks. Any \(d\) independent rows recover the quotient, so their answer code has distance at least \(2e+s+1\), enough for correction. When \(d>1\) the check supports are pairwise distinct, since nonempty proper consecutive segments of that length on the projective cycle have a unique starting point. When \(d=1\) there is only one nonzero direction and these are repeated reads of it; that case presumes repeat observations are allowed.

For the lower bound even adaptively, if there are fewer than \(d+2e+s\) total questions, make two candidate states share their first \(n-2e-s<d\) noiseless replies by pigeonhole. Erase the next \(s\) replies and answer the final \(2e\) queries with a common transcript: at a disagreement take one candidate's true reply at most \(e\) times and the other's at most \(e\) times. Agreement costs nothing and the common transcript keeps the queried coordinates identical in both interpretations. If \(n\le2e+s\) the same argument uses an empty noiseless prefix. The decoder cannot distinguish the candidates.

## Explicit \(p=5,r=3\) and replay

On projective column coordinates take \(T=\left(\begin{smallmatrix}0&3\\1&1\end{smallmatrix}\right)\). Read homogeneous quadratic coefficient triples from degree 0 to degree 2 in the affine coordinate. The six checks are \((0,2,1),(4,0,1),(2,2,1),(1,0,1),(4,4,0),(0,4,0)\). Any five correct one wrong reply; each touches four banks. The same projective-cycle construction was checked over \(p=3,5,7,11,13\), every \(2\le r\le p\): all 20,762 tested size-\(d\) row sets had full rank and every check had its required support.

## Corpus crosswalk

- [Four withheld affine views](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/affine_ray_four_omissions_cross_ratio_quadratic_20261210.md) detect the cross-ratio even at fixed cardinality. Here the cyclic order of omitted views makes the entire matrix of minimal checks invertible on all prescribed subfamilies.
- [Inverse ghost degree spectra](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_ghost_inverse_degree_spectrum_sharp_principal_obstruction_20261210.md) require an allowed actual clock, not a numerical size alone. Elimination of all Gaussian-binomial zeros here likewise uses the actual projective order \(p+1\).
- [Noncyclic relation-module transfer](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_habiro_noncyclic_wild_relation_module_transfer_20261210.md) records the coordinates lost by a cyclic-only answer. Here the cyclic rotation is a construction on auxiliary projective marks, not a collapse of the observer quotient to one coordinate.
- [Plasma's pair law](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/pair_law.tex#L120-L180) describes when nearby starts retain a common mark. The observer result is a contrasting exact finite coding statement: recovering a joint marked quotient is possible only with the appropriate redundancy. It gives no two-start Collatz error claim.
