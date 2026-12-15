# A frieze wedge whose marked count is equivalent to factoring

The [archived one-eighth wedge and cubic Collatz read](https://github.com/eliottcassidy2000/math/blob/57d67e95a184de2238725c2a5723f09770bb82b6/05-knowledge/results/micro_macro_descent_atlas_20261205/THE-EIGHTH-WEDGE-AND-THE-CUBIC-COLLATZ-COORDINATE.md) distinguishes reconstructing a compressed table from following a dynamical arc. The [October addition/multiplication dictionary](https://github.com/eliottcassidy2000/math/blob/36921ed6e5aa0f4998fb8538560d51b4d2346c5d/agents/broadcast/MSG-3220-from-mac-mini-2026-10-19-mac-mini-2026-10-19-duality-t.md) makes the same distinction for additive carries and multiplicative clocks. Here a literal determinant-one chart links three different readouts: a total count equivalent to integer factoring, a bounded decision with certificates for both outcomes, and a fixed-table graph optimization. None of these establishes an unrelativized PH separation or identifies an absolute shtuka.

## Determinant-one lift and the eighth wedge

For odd m≥3 let `F_m(i,j)=1+ij mod m`. Its adjacent minor is exactly

    F(i,j)F(i+1,j+1)−F(i+1,j)F(i,j+1)=1.
Over the integers before reduction, this follows by factoring the two-by-two matrix through its row labels (1,i) and column labels (1,j). In the periodic table modulo m the relation remains valid across the seam. This is an \(SL_2\)-tiling, not a claim that it is a positive finite Conway–Coxeter frieze; compare the separate [additive frieze and multiplication-table construction](https://www.cambridge.org/core/journals/mathematical-gazette/article/abs/additive-frieze-patterns-and-multiplication-tables/541355663416D1A1EE2BC08468D8E209).

Center nonzero row/column labels, take absolute values independently, then transpose to `1≤i≤j≤(m−1)/2`. Transpose preserves F, each single sign reflection sends F to 2−F, and the discarded axes have value 1. The level-one predicate on the nonzero wedge survives all these symmetries. The marked modulus and addresses are retained; a list of unlabelled translated friezes is not part of the claim.

## The level-one count is factoring-complete under deterministic polynomial-time Turing reductions

Let W(m) count level-one cells in the retained wedge (the zero axes excluded), and write

    S(m) = Σ_(a mod m) gcd(a,m),     R(m) = Π_(p^e∥m) p^ceil(e/2).
The total number of ordered zero products is S(m). Subtract the 2m−1 cells on the zero axes, then divide by four for the two independent signs. There are (m/R(m)−1)/2 diagonal cells in the positive quadrant, since the diagonal condition is R(m)∣a. Transpose halves the off-diagonal count but leaves those diagonal cells, so exactly

    8W(m)=S(m)−2m+2m/R(m)−1.
For m=pq with distinct odd primes this reduces to 4W(m)=(p−1)(q−1); one exact count gives p+q and hence both primes. Direct enumeration verified the full identity at every odd m from 3 to 1,599.

For general odd N, an exact-count oracle on the succinct family yields its factorization. Trial-divide all primes ≤ log₂ N and call the remaining odd number n. This keeps p∤e for every remaining p^e∥n. Query only even powers m=n^(2j). Here R(m)=n^j is known without factoring, and the previous formula gives S(m). Counting the gcd sum at each prime power gives

    S(n^(2j))/n^(2j) = Π_(p^e∥n) [1+2je(p−1)/p].
Indeed for a prime power (p^k), each of the k proper valuation layers contributes the same amount (p^k-p^{k-1}), and a=0 contributes (p^k). The product in j is a rational polynomial of degree at most log₂ N with value 1 at j=0. Interpolate using O(log N) queries, all on moduli of O((log N)^2) bits, then factor this polynomial with the [Lenstra–Lenstra–Lovász rational polynomial factorization algorithm](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1982f/art.pdf). Every factor normalized to constant term 1 has linear coefficient 2e(p−1)/p. Its denominator in lowest terms is exactly the odd prime p, and its numerator recovers e. All intermediate rationals have polynomial bit length by ordinary interpolation bounds. Factoring conversely computes W(m) by the formula. This is an oracle equivalence for an **exact count in a succinctly specified family**, not an efficient enumeration of the actual wedge.

## Bounded decision and graph optimization are different readouts

For positive integer B, existence of a level-one wedge cell with smaller coordinate at most B is equivalent to existence of a proper divisor 1<d<m with d≤B. In one direction a nonzero zero product supplies gcd(a,m)>1. In the other use a divisor d and partner m/d, both ≤(m−1)/2 for odd m, then sort. Both YES and NO have a unique canonical certificate: the sorted prime-factor multiset of m, whose product and primalities are checked in deterministic polynomial time (see [AKS](https://annals.math.princeton.edu/2004/160-2/p12)). The decision problem is in UP∩coUP, in particular NP∩coNP; search itself is not a language in those classes. It is enough to factor by binary-searching for the smallest divisor and dividing it away, while the exact wedge count gives a different route above.

If **MC3 denotes Max-3-Cut**, there is a different read of the fixed frieze over F₅. Give each vertex a color in {0,1,2}. For each edge let d be the absolute difference of its two color labels and read F₅(d,d), taking the free axis value at d=0. It equals 1 exactly on uncut edges. Counting the nonlevel-one edges is exactly Max-3-Cut on the original explicit graph, with all colors shared at their vertices. The cutoff |E| recovers Graph 3-Colorability, NP-complete by the [Garey–Johnson–Stockmeyer graph reductions](https://doi.org/10.1016/0304-3975(76)90059-1). The matrix is constant size here; the hard object is a global assignment on the graph. Compare factoring, where the assignment domain grows with the numeric modulus, but the modulus itself is binary and each cell still evaluates quickly. If MC3 has another intended definition, this particular graph reduction does not identify it.

## What addition/multiplication does, and does not, do to PH

The product `F(a,b)−1`, additive transport of addresses, and polarization `2ab=(a+b)^2−a^2−b^2` (2 invertible at odd modulus) are exact arithmetic moves. Over the Boolean subdomain of F₅, AND is product, NOT is 1−a, and OR is a+b−ab. Therefore the matrix of any polynomial-size alternating Boolean formula can be evaluated using the fixed frieze gate and addition with the **same quantifier blocks**. This is representation, not a hierarchy lower bound. Forgetting a shared graph color independently per edge, or identifying histories before proving one legal reply works on each fiber, changes the problem. Compare the [strategy-preserving projection card](https://github.com/eliottcassidy2000/abstract-structures/blob/9e4b334446c83e4efdc1209a06cc17cf832f6908/lagrange/polynomial-hierarchy-marked-projections.md) and the [unrelativized PH docket](https://github.com/eliottcassidy2000/each-problem/blob/main/polynomial-hierarchy/noncollapse.md).

In particular a polynomial-time Turing reduction from Max-3-Cut decision to the bounded-factor language or to this exact count would collapse PH: both reduction targets admit uniquely checkable full-factorization transcripts, and a deterministic polynomial-query computation can certify all its adaptive answers using those transcripts. Then 3-Colorability would lie in coNP, giving NP=coNP. No such reduction is asserted. The [released Roth outer multiplier window](https://github.com/eliottcassidy2000/math/commit/deb074f83b79a0b0c8addc7af737a3dab3bd13b6) makes a useful analogy only at the audit level: proving that a named local cell can be evaluated is not proving that a global read is admitted at a fixed cap.

```js
let checks=0;function factor(n){let a=[];for(let p=2;p*p<=n;p++)if(n%p===0){let e=0;while(n%p===0){n/=p;e++;}a.push([p,e]);}if(n>1)a.push([n,1]);return a;}
for(let n=3;n<=1599;n+=2){
 const k=(n-1)/2;let w=0;for(let a=1;a<=k;a++)for(let b=a;b<=k;b++)if((a*b)%n===0)w++;
 const f=factor(n),D=f.reduce((x,[p,e])=>x*p**Math.ceil(e/2),1);const S=f.reduce((x,[p,e])=>x*(p**e+e*(p-1)*p**(e-1)),1);
 if(8*w!==S-2*n+2*(n/D)-1)throw Error(n);checks++;
}
console.log(checks);
```
