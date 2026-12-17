# All cyclic simplex metric fibres at p²q

For distinct odd primes p,q the [crossed CRT parity mask](https://github.com/eliottcassidy2000/math/blob/2304e93ba5c855c90909514783450a1ae24f28d0/research/circulant-mixed-prime-parity-zeta-mask-and-45-63-census.md) becomes an all-prime classification at order p²q. Every labelled fibre has size 2, 4, or 8, and every size is counted below. It is not an isomorphism-class census. The key extra input beyond the parity mask is conservation of the *named* child sums in the crossed filtration.

## Masks and compatibility

Write the group as Z/p² × Z/q, coordinates x,y. Denote conductors p,q,p²,pq,p²q by A,B,C,D,E respectively; masks are concatenated packet names. Normalize up to converse by keeping E unflipped. For x, use three strata: units, nonzero multiples of p, and zero. A coarse x class means x mod p. Let h=(f−f')/2 and let a,b,c,d be the flip bits of A,B,C,D.

By parity, h equals f times the following bit in each cell (addition in this display is XOR):

| x | y=0 | y≠0 |
|---|---:|---:|
| unit | a | a+b+d |
| nonzero multiple of p | c | b+c |
| zero | 0 | b |

Since E is not flipped, P_E h=0. Consequently, the difference h(x,y)−h(x',y) for two rows in the same coarse x class is independent of y. In the central class compare each x≠0 with x=0. The case b=c=1 is impossible: it would require −f(0,y)=f(x,0) for every such x and y≠0, which fails by oddness in x. If b=1,c=0, this test says that for y≠0 the central x class is constant with sign f(0,y). If b=0,c=1 it says that each nonzero multiple-of-p row is constant in y.

The masks AB, D and CD are also impossible. For AB, on a noncentral coarse class h is f at y=0 and zero elsewhere, so its y=0 values must be constant there. In the central class the averaged h is zero at y=0 and equals f(0,y) at y≠0. Since D is unflipped the difference of these two coarse averages must be independent of y, contradicting oddness. For D and CD apply the same constancy test to f−h, since D is flipped: at y=0 the difference of a noncentral and the central coarse averages is a nonzero odd-over-p number. At y and −y, both nonzero, the noncentral residual average is zero, while the central residual average changes sign. This cannot give that same nonzero difference at both.

The remaining masks and their *necessary and sufficient* tests are as follows. A row is at fixed x, a column at fixed y. “Central” means the coarse x class zero.

| Mask | Test |
|---|---|
| A | Each noncentral coarse x class is constant across both coordinates. |
| B | Each y≠0 column is constant. |
| C | Nonzero multiples-of-p rows are constant in y; inside each noncentral coarse x class the p rows have equal sums over y. |
| AC | Every x≠0 row is constant in y. |
| AD | At y=0 each noncentral coarse x class is constant; at each y≠0 all coarse x classes have equal column sums. |
| BD | At y≠0 the central coarse class is constant; every other coarse class has a column sum independent of y, including y=0. |
| ABD | At each y≠0 every coarse class is constant, and at y=0 every noncentral coarse class is constant. |
| ACD | Both the C and AD tests hold. |

To verify the table, A and B are the one-coordinate averages. C is the difference of the two x averages, averaged over y. AC is the removal of the x-global mean of that y-average. AD is the difference of the two x averages at *each* y, and BD is the coarse x average with its y-mean removed. ABD is the entire coarse x average with the global mean (zero) removed. Compare each expression with the displayed physical mask. For ACD, the first two packets A,D together require the coarse x-average difference of f−h to vanish at every y. At y≠0 this gives exactly the equal column sums of AD (the central contribution of h vanishes by oddness and the forced constant rows). The row comparison from P_E h=0 gives the y=0 constancy of AD. The remaining C condition requires the y-average of f−h to be constant within each coarse class, which is exactly the equal row sums in C. The same identities give sufficiency.

Only four triples can occur as the three nonzero normalized masks of one fibre:

    {A,C,AC}, {A,BD,ABD}, {B,AD,ABD}, {C,AD,ACD}.

Indeed two legal disjoint packet sets compose: their changed-value functions have nonnegative pointwise product and zero inner product. For nested legal sets, their difference is legal (the changed locations of the smaller one are contained in those of the larger one, by the same inner-product argument). These check all pairs except the five partially overlapping pairs outside the listed triples. AC with AD is impossible because the central coarse column sum at y≠0 equals f(0,y), which changes sign, while the noncentral sums would be fixed. AC with ABD, and ACD with either BD or ABD, would require a nonzero multiple-of-p row constant in y to equal f(0,y) for all y≠0. Finally AD with BD would require a noncentral coarse sum independent of y to match the central sum p f(0,y). This proves the list and rules out any larger fibre.

## Closed census

Define
- T=2^((pq+p−2)/2), U=2^((p²+q−2)/2), and G=2^(p−1+(q−1)/2);
- J(L)=Σ_(j=0)^L binom(L,j)^p;
- M the number of p×(q−1) sign arrays with all row sums zero and with half the columns of sum +1 and half of sum −1, in a prescribed order.

The numbers of charts passing A or ABD are T each, and those passing B or AC are U each. The others are

    N_C   = 2^((p+q−2)/2) J(q)^((p−1)/2),
    N_AD  = 2^(p−1) J(p)^((q−1)/2),
    N_BD  = 2^((p+q−2)/2) (Σ_(j=0)^p binom(p,j)^q)^((p−1)/2),
    N_ACD = G M^((p−1)/2).

These follow from equal row or column sums in the table, choosing only one member of each negation pair. For the last formula, choose the y=0 noncentral signs, the fixed nonzero multiple-of-p rows, and f(0,y) on one half of its coordinates. On every remaining noncentral coarse class, the q−1 columns have their prescribed sums f(0,y), and the p row sums over y≠0 are equal, hence zero. This is exactly M on each chosen representative class, with no constraint depending on the order of its plus and minus columns. In terms of elementary symmetric polynomials,
    
    M = [∏_(i=1)^p X_i^h] (e_((p+1)/2)(X) e_((p−1)/2)(X))^h,   h=(q−1)/2.

The first three triples of masks each occur on G charts, by their simultaneous tests; the fourth occurs exactly on the N_ACD charts. Thus put W=3G+N_ACD and I=2T+2U+N_C+N_AD+N_BD+N_ACD. Counting nonzero normalized-mask incidences gives the exact numbers of fibres:

    F₈ = W/8,
    F₄ = (I−3W)/4,
    F₂ = (2^((p²q−1)/2)−I+2W)/2.

For p=3, M is the sum of squared multinomial coefficients h!/(i!j!k!) over i+j+k=h: in each plus column mark its one minus, and in each minus column mark its one plus; the two sets of row counts must agree. At q=5,7 this gives M=15,93 and reproduces the independent [45/63 exact census](https://github.com/eliottcassidy2000/math/blob/2304e93ba5c855c90909514783450a1ae24f28d0/research/circulant-mixed-prime-parity-zeta-mask-and-45-63-census.md), including 36 and 384 eight-chart fibres. The theorem relies on one two-level prime coordinate and one one-level coordinate; it is not a classification at general CRT orders or a Mondrian wiring construction.
