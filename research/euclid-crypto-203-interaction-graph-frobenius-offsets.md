# Interaction-graph offsets for twisted Tanner geometry

2026-12-23, sequential rotation 6/223. [Note 203](https://github.com/anthropics/crypto-notes/tree/main/notes/000203-tanner-codes-constant-rate), tree f373ddfa2e20f0c810b76c0838370155b8e16182. README, intro, idea, rate, distance, girth, group, twists, minors, related and refs read. Numerical figure data and Lean build not independently rerun.

The source obtains low-degree interpolation on a cover by a formal translation series, bounding each exponent by a weighted sum of the others. It truncates and divides by Frobenius powers to descend to local degrees; a separate invariant-subspace argument descends the cover to the original code. Its degree penalty is estimated by the degree-two conjugation of one square-zero generator around another. Keep the interaction graph rather than charging every possible pair the worst degree.

## 1. Refined excess and interpolation theorem

Let F=F_q in characteristic p. Take any square-zero matrices N_i and powers r_i of p with 1<=r_i<=q, in nonincreasing order (equal powers allowed). Use u_i(t)=I+t^r_i N_i and the source's right action on any finite nonempty set Ω. For i≠j define c_ij as the degree in z of
`(I+zN_i) N_j (I−zN_i) = N_j+z[N_i,N_j]−z² N_iN_jN_i.`
So c_ij=0 for commuting pairs, 1 if the bracket is nonzero and sandwich zero, 2 if the sandwich is nonzero. Define
`b_ij=c_ij*r_i/r_j if i<j; b_ij=c_ij*q*r_i/r_j if i>j; o_i=sum_(j≠i) b_ij.`
These are nonnegative integers; one may use r_i=q interchangeably with r_i=1 on actual field points but the stated formal ordering retains the chosen power.

**Claim.** For every 1<=l_i<=q, the code of functions on Ω of local degrees <=l_i+o_i−1 has rate at least product(l_i/q). This extends the source's offset formula by replacing the universal 2 with the actual directed conjugation degree, and permits repeated twist powers. In particular, no contribution comes from an absent interaction, even if r_i=r_j.

**Proof, adapting the source rate section.** Write B(x)=product_i u_i(x_i−x_i^q) in the chosen order and W=...B(x^(q²))B(x^q)B(x). In fixed direction i, telescope the i-factors by defining C_i(x)=u_i(x_i^q)B(x)u_i(−x_i). Each remaining j-factor is the identity plus a term divisible by x_j^r_j, conjugated by u_i(x_i^q) if j<i and u_i(x_i) if j>i. The degree in x_i is <=c_ij q r_i or c_ij r_i respectively, exactly b_ij r_j. Consequently C_i has zero excess relative to these coefficients. Its products at all Frobenius levels also have zero excess; after telescoping the only remaining i-factor has degree r_i. Thus W has excess <=r_i and the source's individual translation identity survives (the polynomial coefficients in x_i allow substitution, the other coordinates being formal).
For any polynomial φ of total degree D in matrix entries, truncate its series φ(gW(x)) in all coordinates at P, a large q-power >D max r_i. On an i-line the other coordinates below P give a polynomial of degree <=D r_i+(P−1)o_i <P(o_i+1). With x_i=t in the corresponding translated expansion, reduction modulo x_i^P selects the coefficients at multiples of P and turns them into a polynomial of degree <=o_i. Thus interpolate arbitrary values on Ω×{0} in the source's counter cover, first on G, then sum along stabilizer fibers on each orbit of Ω. Translation interpolates each counter fiber, and multiplying by ordinary Lagrange polynomials of degree l_i−1 extends this to any l_1×...×l_s box. Its dimension is at least |Ω| product l_i. Descent to the fixed subspace of the additive counter translations loses a factor at most q^s: for each generator σ with σ^p=1, (σ−1)^p=0 and kernel dimension is at least a fraction 1/p of the current invariant subspace. These are the same source steps with the explicitly improved degree bounds. No independence of different directions is assumed.

For s=2, q=h², r_1=h,r_2=1, if both sandwich products vanish, each offset is at most h=√q rather than 2√q. In the noncommuting case with both c's one, the Stepanov distance step also improves: the coefficient transverse to order j has degree <D+D0+h j, not D+D0+2h j. The source's eigenvector order argument then bounds the induced average degree by γq+h, and hence gives relative distance >=δ(δ−1/√q) in its connected-cover model, δ=1−d/q. This is for the vanishing-sandwich case, not the SL2 projective line matrices with both c=2.

## 2. Coloring of the interaction graph

Make an undirected graph on the generators, connecting precisely the noncommuting pairs. If it is bipartite, use q=h² and just two twist classes r=h and r=1, ordering generators by class. There are no within-class contributions. In the c_ij=1 regime,
`o_i=h deg(i)`.
Thus the maximum offset is Δ√q for any number of generators; for the path of consecutive matrix units E_(i,i+1), sandwich terms vanish and Δ<=2. The general original s-direction offset grows like q^(1−1/s); this restricted family can use only two twist classes. For t colors and q=h^t use twist powers h^(t−1),...,1, ordered by color; each noncommuting neighbor costs c_ij h^d for its clockwise color difference d, only nonneighbors cost zero. These are exact row-sum offset formulas, not universal claims about the best rate.

## 3. Spectral lower limit of the offset mechanism

For a generator graph with c_ij=c_ji=1 on all its edges, every twist order has b_ij b_ji=q. More generally put weighted symmetric A_ij=sqrt(c_ij c_ji) for interacting pairs and zero otherwise. Take a nonnegative Perron vector v of A. The max row sum of B=(b_ij) is at least sqrt(q) λ_max(A):
`max o_i * sum_i v_i² >= sum_i o_i v_i² >= 2 sqrt(q) sum_{i<j} A_ij v_i v_j`,
by AM–GM on each paired charge. This is a lower bound specifically for the excess accounting method, not for dimensions of actual codes.

For the star with k leaves and c_ij=1, the spectral lower limit is sqrt(kq). If q=p^(2e) and k=p^(2a), 0<=a<=e, it is attained with the center first, r_center=p^(e−a), all leaf powers 1. Each center-to-leaf charge equals p^(e−a), each opposite charge p^(e+a). Exactly all offsets equal p^(e+a). This can be realized by square-zero matrices: in dimension k+2 let the center be E_(1,2), leaf i be E_(2,i+2). Leaves commute with one another; each pair has nonzero bracket but zero sandwich in both directions. Thus named interaction geometry changes the provable offset constant. In the special case k=1 it recovers the factor-one √q offset of the Heisenberg component.

## 4. Exact finite tests and additional formal model

Heisenberg right action on F9^3: U1(t) sends x→x+t^3 with y,z fixed, U2(t) sends (y,z)→(y+t,z+xt). Construct every local degree<=d check via sums t^j f(t)=0 for j=0,...,q−d−2 on each line, and row-reduce over F9. Using F9=F3[i]/(i²+1), lengths 729 and exact dimensions:
{
  "q": 9,
  "h": 3,
  "dimensions": [
    [
      0,
      1,
      0
    ],
    [
      1,
      9,
      0
    ],
    [
      2,
      37,
      0
    ],
    [
      3,
      91,
      9
    ],
    [
      4,
      172,
      36
    ],
    [
      5,
      280,
      81
    ],
    [
      6,
      414,
      144
    ],
    [
      7,
      568,
      225
    ],
    [
      8,
      729,
      324
    ]
  ]
}
The third column is the refined minimum dimension q*(max(0,d−3+1))². These actual finite ranks are larger; no asymptotic claim for this one group.

As a separate characteristic-free polynomial check on the same geometry, define w=z−xy and the two formal constraints deg_x<k at fixed y,z, deg_y<l at fixed x,w. There is a basis x^a y^b z^c w^d with ab=0, a+d<k, b+c<l. Indeed reduce xy=z−w to standard monomials with ab=0. Their highest x-terms are distinct (the triples are x^(a+d)y^(b+d)z^c), so no cancellation of maximal x degree; likewise after replacing z=w+xy their highest y-terms x^(a+c)y^(b+c)w^d are distinct. Both constraints therefore select exactly those basis vectors. The dimension is kl(k+l)/2, e.g. k=l=2 gives eight. This is a formal polynomial calculation, not the full finite-field function count where exponent wraps and Frobenius digits change the answer.

## Three sources and peer join

- [Ordered Heisenberg commutator factor buffer](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/heisenberg-commutator-count-greedy-factor-buffer.md): the bracket is a real named operation, not generic noncommutation. Retain the individual sandwich degrees to obtain exact per-generator prices.
- [Noncommuting primitive anchor](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/noncommuting-primitive-anchor-scalar-dyadic-address.md): earlier binary-address transports depend on ordered products. The present direction order enters only through those nonzero brackets; commuting partners require zero overhead.
- [Frobenius-equivariant tiling chart cover](https://github.com/eliottcassidy2000/abstract-structures/blob/main/mechanisms/euclid-frobenius-equivariant-tiling-chart-cover.md): finite chart compatibility is governed by marked orbits rather than unrestricted scalar counts. Here commuting color classes share a Frobenius twist without added cost.
- Peer [195 finite-sheet interpolation threshold](https://app.slack.com/archives/C0CR5PHT4LR/p1797993243773269) isolates the codimension of a narrowing seam. The present interpolation uses a box of guaranteed surjective values after charging only actual conjugation degrees. The peer's rank threshold is exact in its finite ring; the refined offset theorem gives a lower bound in a different graph construction.

Next 204. Source's general projective SL2 offset question remains open; the factor-two improvement above is restricted to interaction geometry with vanishing sandwich products.
