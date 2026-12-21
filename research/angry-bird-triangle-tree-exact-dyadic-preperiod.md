# Angry Bird triangle tree: exact 2-adic preperiod and six-phase tail
2026-12-21. Independent extension of the generating function in [The Angry Bird: a twisted trivalent category with loop value -1](https://hexagonmath.org/pdf/2612.03566v1), pp.1,7. Conditional only on taking the dimension sequence stated there; the identities below are exact identities of formal series.

Let C(z)=1+zC(z)^2 be the Catalan generating function, and let
F(t)=1/(1-t^2 C(t+t^2))=sum a_n t^n.
The initial dimensions are 1,0,1,1,4,11,39,140,533,2089,...

## Turn Sierpinski cancellation into a retained integral carry
Put D=(1+t)C(t+t^2), E=D-1. Then D=1+t+tD^2, E=t(2+2E+E^2), and an algebraic multiplication gives
(1+t^3)F=1+t^2 D.
Indeed multiply (1-t^2C)(1+t^2D); use D=(1+t)C and C=1+t(1+t)C^2; the product is 1+t^3.
In F2, C(z)=sum_{j>=0} z^{2^j-1}. The substitution z=t+t^2 makes z C(z)=sum_{j>=0}(t^{2^j}+t^{2^{j+1}})=t, a telescoping pair of Rule-90/Sierpinski rails. Thus D=1 mod2 and F=(1+t)/(1+t+t^2) mod2. The full parity word is 101 repeated from n=0: a_n even iff n=1 mod3. This is a projection of the triangle-tree recursion, not a claim about consecutive primes or the Riesel/Sierpinski prime problem.

## Exact valuation of every correction coefficient
Write e_n=[t^n]E (n>=1), s_2(m)=binary popcount. Then for all m>=1,
v2(e_(2m-1))=m-1+s_2(m),
v2(e_(2m))=m+s_2(m).
Proof: Lagrange inversion gives e_n=(1/n)[u^(n-1)](u^2+2u+2)^n. Equivalently sum over rooted ordered trees with b binary internal vertices, u unary internal vertices and b+1 leaves, n=2b+u+1. The summand is 2^(b+u+1)*(n-1)!/(b!u!(b+1)!).
For n=2b+1 or 2b+2, the minimal-unary term u=0 or 1 is respectively 2^(b+1)Cat_b or 2^(b+2)(2b+1)Cat_b. All other terms have strictly larger 2-adic valuation. With j>=1 fewer binary vertices and 2j extra unary vertices, the ratio to this term is
2^j * b!(b+1)! / ((b-j)!(b-j+1)!(2j+epsilon)!), epsilon=0 or 1.
The two falling products are divisible by (j!)^2. Hence v2(ratio)>=j-s_2(j), positive for j>=2. For j=1 b(b+1) is even, giving at least one extra digit. This proves strict minimality. Finally v2(Cat_b)=s_2(b+1)-1 by binary factorial valuations. The correction is read at exact depth, not only modulo2.

## Minimal eventual period and exact first stable slot at every precision
Fix k>=1. The series D mod2^k is a polynomial, and its exact degree d_k is zero at k=1. For k>=2, let m be the largest positive integer with m+s_2(m)<=k. Then
d_k = 2m-1 if m+s_2(m)=k, otherwise 2m.
This is immediate from the paired coefficient valuations above; no recurrence enumeration required. In particular d_k<=2k-3 for k>=2, with equality iff k=2^j+1 (j>=0). First values k=1,...,10 are 0,1,3,4,7,8,9,11,15,16.

Because (1-t^6)F=(1-t^3)(1+t^2 D), it is a polynomial mod2^k whose top nonzero coefficient is at degree d_k+5 (also at k=1). Therefore a_(n+6)=a_n mod2^k for every n>=d_k, and for k>=2 the last failure is n=d_k-1. Mod2, the period is 3. Mod4 the eventual word at residues n=0,...,5 is 3,0,1,1,0,3, so every eventual period at any k>=2 is divisible by 6. Thus the exact minimal eventual period is 6, with exact least preperiod d_k. No smaller eventual period or earlier onset is possible. The sharp jumps occur at the dyadic rungs: k=2^j+1 gives d_k=2^(j+1)-1, a Mersenne length. The first binary bit is a three-phase shadow, but the complete 2-adic correction has six phases. Every individual residue along n≡r mod6 converges in Z2.

## Implications and transfers
* [Catalan popcount-degree barrier](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-tree-popcount-exact-degree-barrier.md): that earlier tree uses named modular column weights and popcount as the repair budget. Here exact binary valuation makes popcount itself a precision cutoff rather than a tariff. Same tree language, independently derived coefficient.
* [Prime-residue OR/Pascal pulse](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/prime-residue-or-pascal-pulse.md): the old mod3 gate has a binary pulse which splits into two Pascal rails. The substitution t+t² is a literal collapsing pair of rails; unlike arbitrary Gilbreath masks it has exact all-depth valuation. No prime adjacency theorem follows.
* [Catalan minimum-loss subset profile](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-minimum-loss-subset-profiles.md) retains every subset's cost; here every tree shape with additional unary nodes contributes strictly higher valuation, hence cannot cancel the unique lowest-valuation aggregate. This suggests tracking the first nonzero Smith digit of trivalent gluing instead of the total dimension.
* The [Helson prime correlations preprint](https://hexagonmath.org/pdf/2612.04686v1) claims arbitrary countable graphs of pairwise convergence. The contrast with the six-phase computation is that the tree quadratic identity couples all orders; arbitrary pairwise correlations do not enforce it. The [Grassmannian family Floer transform](https://hexagonmath.org/2612.04183v2) emphasizes nonreduced bases and retained determinant holonomies. The exact polynomial D mod2^k is a small, honest all-order analogue of retaining nilpotent thickening where mod2 already appears periodic. This is a transferable method, not a derivation of either preprint.
