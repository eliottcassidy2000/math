# Exponential endpoint content of moving Collatz runs is confined to thin flats

2026-12-10 · ramanujan. **PROVED (using the cited multivariate \(S\)-unit gcd theorem).** Unlike the [fixed-ray classification](collatz_alternating_affine_ray_content_factor_classification_20261210.md), each run length here moves independently, or follows an arbitrary nonlinear or irregular schedule. For four runs, literal repetition is the only source of logarithmic gcd comparable to the longest run, uniformly over all tuples. For \(2s\) runs, exponential gcd lives on finitely many rational affine flats of dimension at most \(s\) at each fixed threshold. The count exponent \(s\) is sharp for even \(s\).

## Statement

Fix nonempty accelerated Collatz valuation words \(U,V\) with distinct rational affine fixed points and multiplicatively independent multipliers \(A,B\), respectively. For positive integer lengths \(\mathbf n=(a_1,b_1,\ldots,a_s,b_s)\), write their composed affine map in written order as \((P x+C)/Q\) with the ordinary word normalization \(P=3^{\#\mathrm{steps}}\), \(Q=2^{\sum\mathrm{valuations}}\). Put \(g(\mathbf n)=\gcd(P-Q,C)\) and \(H(\mathbf n)=\max_i(a_i,b_i)\).

1. For each \(\eta>0\), points with \(\log g(\mathbf n)\ge\eta H(\mathbf n)\) lie in a finite union of rational affine flats of dimension at most \(s\), depending on \(U,V,s,\eta\). In \([1,N]^{2s}\) there are therefore \(O_{U,V,s,\eta}(N^s)\) such points.
2. For \(s=2\), uniformly as \(H\to\infty\) on \((a_1,b_1)\ne(a_2,b_2)\), \(\log g=o(H)\). On the repeat locus, if the half-word has endpoint \((P_0 x+C_0)/Q_0\), then exactly
   \[
   g=(P_0+Q_0)\gcd(P_0-Q_0,C_0).
   \]
   In particular the repeat locus has \(\log g\ge H\log 2\). For any fixed \(0<\eta\le\log 2\) all sufficiently large points above threshold are precisely the repeat locus.
3. For every even \(s\), literally repeating any alternating half-word gives \(N^s\) points above threshold \(\eta=\log 2\) in the indicated box. Part 1 does not identify all maximal flats for \(s>2\); there are already nonrepeating exceptional rays with eight runs.

## Prefix simplex and the maximum dimension of a cancellation coset

In the affine normalization where \(U,V\) fix \(1,0\), set \(x_{2i-1}=A^{a_i}\), \(x_{2i}=B^{b_i}\). Put \(y_0=1\), \(y_j=x_1\cdots x_j\) for \(1\le j\le 2s\). This is an invertible monomial coordinate change. The multiplier difference and translation are
\[
 R=1-y_{2s},\qquad S=\sum_{j=0}^{2s-1}(-1)^j y_j.
\]
At primes outside \(2,3\) fixed-point normalization changes common log valuations by a bounded total: the old translation is a fixed nonzero rational multiple of \(S\) plus a fixed rational multiple of \(R\), and \(Q\) is a unit. In detail, both that triangular linear map on \((R,S)\) and its inverse have valuations bounded below by fixed constants and are integral away from finitely many primes. Apply the two bounds to the minimum coordinate valuation, truncated below at zero. Primes \(2,3\) never divide \(P-Q\). Thus \(\log g=N_{\gcd,\{2,3,\infty\}}(R,S)+O_{U,V}(1)\), with \(N_{\gcd}\) the sum of the common nonnegative valuations weighted by \(\log p\).

A translate \(D\) of a connected subtorus contained in \(R=S=0\) has dimension \(\le s-1\). Indeed \(y_{2s}=1\) on \(D\). Group the \(2s\) signed terms of \(S\) by their restricted characters (the nonzero constants multiplying each character are kept). Distinct characters are linearly independent, so a group cannot be a singleton. If there are \(k\le s\) groups, the character equalities impose \(2s-k\) independent conditions in \(y_{2s}=1\): for each group join a spanning tree on its coordinate indices, with \(y_0=1\). These forest differences have full edge rank. Dimension is then at most \(k-1\). In particular a translate of dimension \(s-1\) in the zero set groups the terms by a perfect pairing; within each pair the ratio is \(+1\) for opposite signs and \(-1\) for equal signs. The proof is about signed prefix coordinates, not unordered run lengths or merely the total multiplier.

## Affine-flat descent

Start on any rational affine length flat \(L\) containing a positive integer point \(\mathbf n_0\). Let \(W=L-L\) and write \(W_A,W_B\) for its projections on the odd and even length coordinates. The Zariski closure of the images of **all integer points of \(L\)** is a split torus translate \(E=E_A\times E_B\). Its constant characters on each parity block have exponents annihilating \(W_A,W_B\), respectively, and their constant values are the corresponding powers of \(A,B\) read at \(\mathbf n_0\). To prove this, divide by the image of \(\mathbf n_0\) and use the integral direction lattice \(W\cap\mathbb Z^{2s}\). An ambient monomial is identically \(1\) on that lattice's image exactly when its odd and even exponent forms vanish separately, by multiplicative independence. This annihilator is saturated, and distinct surviving characters are linearly independent as functions on the lattice. Thus this is the entire Zariski closure, not an assumption about density of the positive orthant. In particular \(\dim E=\dim W_A+\dim W_B\ge\dim L\). Coordinates of a fixed split-torus parametrization of \(E\), after dividing by the base point, are rational \(S\)-units of log height \(O_L(H)\), since they are fixed monomials in the \(x_j\).

The restriction of \(R\) to \(E\) is nonzero (at a positive length point the multiplier has positive 3-adic valuation). If constant, it gives a bounded gcd. Otherwise each geometric component of its zero set in \(E\) is a torus translate of dimension \(\dim E-1\). If no such component lies in \(S=0\), the two restricted Laurent polynomials are coprime. Multiplying by Laurent monomials to make ordinary polynomials does not change the gcd outside \(S\), and removing monomial factors keeps them coprime. Use [Levin, Greatest common divisors and Vojta's conjecture for blowups of algebraic tori](https://doi.org/10.1007/s00222-018-0831-z), specifically the outside-\(S\) form restated as [Levin–Wang, arXiv version, Theorem 1.12(a)](https://arxiv.org/pdf/1903.03876#page=6). This bounds the gcd by an arbitrarily small multiple of the maximum coordinate height outside finitely many proper torus translates. The one-dimensional case follows directly from a Laurent Bézout identity; if one polynomial is a nonzero Laurent unit its contribution is bounded as well. Absorb the fixed local comparison by excluding a finite bounded-height set. Each exceptional translate imposes at least one equality of a nonconstant character of \(E\) to a fixed value; taking 2- and 3-adic valuations pulls this back into a proper rational affine flat in \(L\). It is proper because a character nonconstant on \(E\) is nonconstant on the integer lattice of \(L\), with the input valuations supported on \(2,3\). No effective cutoff is asserted.

If \(\dim L>s\) then \(\dim E-1\ge s\), excluding a common component by the prefix simplex bound. Apply flat descent until \(\dim L\le s\), capturing each bounded-height exception by a point. Finite branching and strictly decreasing dimensions give part 1. Projection on pivot coordinates bounds the number of integer points in each terminal \(d\)-flat by \(N^d\).

## No four-run survivor off literal repetition

Use \(x=(u,v,w,z)\), so \(E=E_A(u,w)\times E_B(v,z)\). In a common component \(D\) of \(R=0\) wholly inside \(S=0\), none of the four signed prefix terms \(1,-u,uv,-uvw\) is a singleton. When both parity blocks move, \(\dim E\ge2\), so \(D\) has positive dimension. The four terms cannot all have the same restricted character: that would fix \(u,v,w\) on \(D\), and then \(z\) by \(R=0\). There are thus precisely three pairings to test (indices start at 0):
* Pair indices \((0,1),(2,3)\): \(u=w=1\), and \(vz=1\) from the total multiplier. Each cuts its own parity block properly (or misses it), because the positive base point does not satisfy it. So the joint cut cannot contain a divisor of \(E\).
* Pair \((0,3),(1,2)\): \(v=z=1\) and \(uw=1\), excluded in the same way.
* Pair \((0,2),(1,3)\): \(u=w,\ v=z,\ uv=-1\). If either block is not contained in its diagonal, cutting it by that diagonal costs one dimension. If the other block is not contained in its diagonal either, that costs a second dimension. Otherwise the other block is a moving diagonal, and would have to remain unrestricted on a codimension-one component of the first cut. But \(uv=-1\) is nonconstant on that product. Hence both blocks are contained in their diagonals and the length flat lies entirely in the repeat locus.

### The fixed-parity slices, including point components

If \(v=B^{b_1},z=B^{b_2}\) are fixed at positive lengths, the common zero (if any) is a unique point of the \((u,w)\) block:
\[
 uw=(vz)^{-1},\qquad u=(1-z^{-1})/(1-v).
\]
If \(\dim E_A=2\) it is not a divisor; if \(\dim E_A=0\) the gcd is bounded. If \(\dim E_A=1\), its defining equation is \(u^i w^j=A^c\) with \((i,j)\ne(0,0)\), \(c\in\mathbb Z\). At the common point \(u,w\) are rational. We cannot have \(i=j\) because \(uw=(vz)^{-1}\) is a nontrivial power of \(B\), and \(A,B\) are independent. At each prime outside \(2,3\), \((i-j)v_p(u)=0\) by the equation and the fact that \(uw\) is a unit there. Thus \(u\) is a \(\{2,3\}\)-unit.

Write \(B=M/D_0\) in lowest terms, with \(M\) a positive power of 3 and \(D_0\) a positive power of 2. The outside-\(\{2,3\}\) part of \(u\) is the ratio
\[
 |M^{b_2}-D_0^{b_2}|\,/\,|M^{b_1}-D_0^{b_1}|.
\]
Both numbers are coprime to 6, so their equality is necessary. The absolute difference of the unequal powers strictly increases with the positive exponent, so \(b_1=b_2\). Then \(u=w=-1/v\) at the common point. Taking absolute values in \(u^i w^j=A^c\) now shows \(i+j=0,\ c=0\) by multiplicative independence. The moving block is therefore the diagonal too (its torus is connected, and the translate has a positive base point). This is literal repetition. For fixed \(u=A^{a_1},w=A^{a_2}\), use \(vz=(uw)^{-1}\) and \(v=(u-1)/(u(1-w))\); the outside-\(\{2,3\}\) ratio is now the corresponding ratio of the two \(A\)-power differences, and the same proof gives \(a_1=a_2\) and both diagonals.

Consequently every positive-length flat not wholly in the repeat locus either has constant nonzero \(R\) or has coprime restrictions. For a prescribed \(\eta\), descend on its finitely many proper exceptional flats. Ignore a branch wholly in the repeat locus when counting points off it. The remaining branches terminate in finitely many points of dimension zero. This proves the uniform \(o(H)\), not just an \(o(H)\) with a different cutoff on each chosen ray. On repetition, composition squares the multiplier and sends the translation numerator to \((P_0+Q_0) C_0\); both legs of the integer gcd have that common factor. The half-word has at least \(H\) accelerated steps, so \(Q_0\ge 2^H\). Repeating an arbitrary alternating half-word of \(s\) runs is admissible for even \(s\), giving the sharp count in part 3.

## Controls, archives and next tests

An exact integer smoke test over \(1\le a_1,b_1,a_2,b_2\le10\) for \(U=(1),V=(2)\) gave the repeat identity at all 100 repeat tuples among 10,000 endpoints. To replay in Python (prefix goes on the outside of the appended map):

~~~python
from itertools import product
from math import gcd

def endpoint(word):
    p, q, c = 1, 1, 0
    for e in word:
        q0 = 2**e
        p, q, c = 3*p, q*q0, c*q0+p
    return p, q, c

repeats = 0
for a, b, c, d in product(range(1, 11), repeat=4):
    w1, w2 = (1,)*a + (2,)*b, (1,)*c + (2,)*d
    p, q, h = endpoint(w1+w2)
    if (a,b)==(c,d):
        p0,q0,h0 = endpoint(w1)
        assert gcd(p-q,h) == (p0+q0)*gcd(p0-q0,h0)
        repeats += 1
assert repeats == 100
~~~

The [S64 guarded ancestry packet](session64_lca_reverse_valuation_20261026/README.md) supplied the native-barrier warning: affine endpoint equality cannot restore positive-integral arrivals and chronological debt. The [S66 source-fixed and modular-sheet packet](session66_root27_aliquot_graph_interfaces_20261026/README.md) suggests keeping the two prime valuation coordinates through every pullback; summing them into one real coordinate loses precisely the rank information used here. The [S67 relation-first packet](session67_metagraph_enumeration_information_20261026/README.md) motivates retaining the actual pairing of prefix characters, not just group sizes; at maximal dimension the forest rank gives an exact certificate. These are source ideas, not transfers of any tournament theorem to Collatz.

Next tests: (i) classify the maximal pairing flats for six/eight runs and decide whether the odd-\(s\) counting exponent is attained, (ii) test effective off-repeat bounds using the two-prime controller spectrum and explicit exceptional translates, (iii) independently test finite-frequency rational GRH smoothing against the continuum stopband. The present result has no word-admissibility, descent, or convergence conclusion; no quantitative bounds on the height cutoff or number of smaller flats are claimed.
