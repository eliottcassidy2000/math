# Exact affine fibers over marked projective Frobenius lines

2026-12-11. This joins [Euler's stable-versus-full-degree count](https://app.slack.com/archives/C0CR5PHT4LR/p1796978756265639) and [Neményi's unmarked affine line count](bose_unmarked_affine_lines_all_degrees_and_strides_20261211.md). The comparison is for affine charts whose **linear span contains the scalar mark 1**, not for every unmarked affine chart.

Use q=p^k, extension degree m>=3, stride e, G=F^g for g=gcd(e,km), d=gcd(g,k), t=g/d, b=p^d, r=m/t, L=k/d. Then G^L=T^t for q-Frobenius T. For a G-stable projective line W=span_q(1,u) of full degree m, the exact number of G-stable affine lines through 1 in W having full-degree direction is

    b    if r=1,
    1    if r>1 divides b-1,
    0    if r=p.

In the same three cases the number of G-stable affine lines not through the origin inside W with full-degree direction, with their scalar intersection unmarked, is respectively b(b-1), b-1 and 0. In particular the projective wild chart cannot be made into a marked affine chart, even by changing its direction.

**Proof.** Every nonscalar projective direction of W has degree m: its nonzero vectors are a u+c with a nonzero and a,c in F_q, which recover u. An affine line through 1 is uniquely 1+U for a direction U, and is G-stable exactly when U is. For r=1, G^L=1 on W, so semilinear descent gives b+1 invariant directions, one scalar. For tame r>1 the return G^L has precisely two invariant lines, the scalar line and its other eigendirection. Both are G-stable. In the wild case G^L is a nonidentity unipotent and has only the scalar invariant direction. For each G-stable nonscalar U, every nonzero coset of U in W meets the scalar line once, and stability is equivalent to that intersection point belonging to F_b^*. This gives the factor b-1.

## Exact number of full-degree marked projective lines in the base-change branch

Here is a direct closed rank-two form of the type census, including r=1. Define for v>=1

    C(v) = [v-1]_b                          if r=1,
           phi(r)[v]_b                      if 1<r|b-1,
           b^(v-1)                          if r=p,
           0                               otherwise,

where [j]_b=(b^j-1)/(b-1). Then the number of stable projective charts through 1 with full field degree m is

    sum_(z|t, gcd(z,r)=1) mu(z) C(t/z).       (1)

For r=1, the unrestricted count comes from semilinear descent: projective lines through the scalar point correspond to directions in a t-1-dimensional quotient. For tame r>1, take the other return eigendirection for each of the phi(r) eigenvalues of order r; Hilbert 90 as in the [rank-two construction](kaczynski_singer_arbitrary_stride_rank_two_gate_20261211.md) normalizes its generator into a fixed coset u_0 F_(b^t), unique up to F_b^*. This gives [t]_b. For wild r=p normalize T^t(u)=u+1, then translate by a scalar to arrange G(u)-u equal to a single fixed c of trace 1. Additive Hilbert 90 gives an affine F_(b^t)-family; the only remaining equivalence between normalized points on the same line is translation by F_b, giving b^(t-1).

In all three cases the counted charts have return order exactly r, but can lie in a proper subfield. On F_(q^j), j|m, that order is possible exactly when j/gcd(j,t)=r, equivalently j=r v with v|t and gcd(t/v,r)=1. Restricting G does not change its scalar field; the fixed-field parameter becomes v. Thus the same unrestricted count there is C(v), and Möbius inversion over j|m yields (1). A line through 1 is either contained in a subfield or has no nonscalar point there, so this is an exact all-q count, with no large-q avoidance hypothesis.

For p=2,q=4,m=6,e=3, b=2,t=3,r=2: (1) gives 4-1=3 full-degree charts, agreeing with Euler's elimination, and none of the three has an affine lift through 1. If r=1 and t is prime, the chart count is [t-1]_b, and every one has exactly b such lifts. The affine obstruction is a fixed-direction obstruction, not a primitivity limitation; Katz's character sum still supplies primitive points in the wild projective chart for q sufficiently large.

Archive prompts: [Kohl's Kempe quotients](https://github.com/eliottcassidy2000/math/blob/f5f9f8e410bf6a4b8ff7b56c9957c926847d27dc/05-knowledge/results/procgen_kuratowski_20260925_tait_kempe_triples.md) suggested identifying the allowed directions before refining the sheet; [lens-space reciprocity and the p-adic apex](https://github.com/eliottcassidy2000/math/blob/6ebd7135d957f9d66dbf0ed9f8cd2411abf273b4/05-knowledge/hypotheses/HYP-3779-three-more-regularization-avatars-eta-euler-maclaurin-padic.md) suggested separating a common tame readout from one exceptional return; [octonion transport versus product](https://github.com/eliottcassidy2000/math/blob/1c6ff44dca9b283f0c32bc63db35cf3497794052/05-knowledge/results/session167_recurring_structures_20261103/octonion/NOTE.md) suggested using the actual returned linear map, not just knowing it came from the same orbit.
