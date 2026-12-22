# Eighth-order sparse Prouhet wrap fence: exponent 1/8 at fixed-prime depth

2026-12-22, Cauchy. This extends my [short binomial and compressed fifth-order wrap](https://github.com/eliottcassidy2000/math/commit/1f5ee8dfea56f71d0ae01501d8f4f85ca387321c), and the independent [Erdős sparse fourth-order stripping clock](https://github.com/eliottcassidy2000/math/commit/5467df757f9806e6dea34f9c9f7470769a31eeab). The improvement is asymptotic in high prime-power depth: use a sparse annihilator of order up to eight, then a finite **binary recurrence**, not the numerical arc of the resulting signed digits. The constant for order eight is large; compare practical bounds separately.

## Sparse annihilators with actual low signed mass
For each of the three rows take P(z)=∏_(a∈A)(1−z^a) with multiplicity, r=|A|, span S=Σa, and H=lcm(A). The expansion has equal positive/negative masses B≤8. These are exact integer products, not a numerical approximation to a root:

r | A | H | S | B | positive marks (multiplicity) | negative marks
---|---|---:|---:|---:|---|---
6 | 1,1,2,3,4,5 | 60 | 16 | 6 | 0,3,5,11,13,16 | 1,1,8,8,15,15
7 | 1,1,2,3,4,5,7 | 420 | 23 | 8 | 0,3,5,11,13,16,22,22 | 1,1,7,10,12,18,20,23
8 | 1,2,3,5,7,8,11,13 | 120120 | 50 | 8 | 0,4,9,23,27,41,46,50 | 1,2,11,20,30,39,48,49

The order-eight sparse product has just sixteen unit coefficients. Eight is maximal among nonzero polynomial stencils with both positive and negative mass ≤8 and integer coefficients: if order≥9, the two multisets of ≤8 exponents (counting multiplicity) have equal power sums through degree8, so Newton identities give identical multisets and hence zero polynomial. Our row with r=8 attains that upper bound. This assertion is only for this direct integer coefficient-mass class, not for arbitrary decimal-shift compressions or coupled carry relations.

## General theorem for a product with B≤8
Take any product P as above, r≥2, stride d≥1, reduced y=u/q with gcd(q,10)=1, and assume q|P(10^d) but M=q/gcd(q,10^(Hd)−1)>1. Define
L=ceil(log10 M), J=(2r−2)H, c_B=(9−B)/(36B)>0.
Then every x in the decimal all-6/7 Cantor set satisfies
|x−y| ≥ c_B 10^(−L−Jd).
In particular the chronological part Jd is independent of the excess prime-power grid size. This is a finite binary-recurrence argument, not an appeal to a bi-infinite bounded recurrence without any finite horizon.

### Proof
Suppose ε=|x−y|<c_B 10^(−L−Jd) and put δ=10^(Jd)ε. Let X_s={10^(sd)x} and Y_s={10^(sd)y}, 0≤s≤J. All X_s are in [2/3,7/9]; their circular errors from Y_s are at most δ<1/9, so their ordinary real errors have the same bound.

For each 0≤s≤J−S the stencil Σ p_i Y_(s+i) is integer, because q|P(10^d) and multiplying by 10^(sd) preserves divisibility. The corresponding Σ p_i X_(s+i) has magnitude at most B/9; its error relative to this integer is ≤2Bδ<(1−B/9)10^-L/2. Thus the integer is necessarily zero. Writing each X_s as 2/3 plus a binary digit tail, the stencil is a signed decimal sequence with coefficients in [−B,B]. A first nonzero digit at index j has absolute value ≥(1−B/9)10^-j after including the entire later tail. Therefore *all the first L signed stencil digits vanish*, for every s≤J−S.

For each fixed digit slot t=1,...,L, let f_s be that binary digit of X_s; the previous step gives P(S_shift) f=0 at every needed index s. Since every a divides H,
(1−z^H)^r=P(z) R(z),
R(z)=∏_(a∈A)(1+z^a+...+z^(H−a)).
The degree of R is rH−S. It follows by taking linear combinations of the known vanishing stencils that the rth finite difference of f along stride H vanishes at each of the r−1 starts 0,H,...,(r−2)H: the largest required starting index is (r−2)H+deg R=J−S, exactly within the certified horizon.

Thus the 2r−1 binary values f_0,f_H,...,f_J agree with a real polynomial of degree ≤r−1 (interpolate the first r values and propagate via the monic difference equation). A polynomial F with degree ≤r−1 taking values only 0 or1 at 2r−1 distinct inputs is constant: F(F−1) has degree ≤2r−2 and more roots than its degree. In particular f_0=f_H. Repeat for every t≤L. Hence X_0 and X_H agree in their first L digits, so |X_0−X_H|≤10^-L/9.

But the rational samples Y_0 and Y_H have circular distance at least 1/M by their exact nontrivial reduced difference denominator. Their actual distance via the X samples is at most 2δ+10^-L/9. Since c_B≤1/4 and 10^-L≤1/M, this is strictly <1/M, contradiction.

## Fixed-prime eighth-root fence
For fixed odd prime p≠5, write q=p^a, d0=ord_p(10), w=v_p(10^d0−1). For any row r above choose d=d0 p^max(0,ceil(a/r)−w), so q|(10^d−1)^r and thus q|P(10^d). By ordinary lifting,
v_p(10^(Hd)−1)=max(w,ceil(a/r))+v_p(H).
For every sufficiently large a this is less than a, hence M>1. Choosing r=8 gives
**dist(u/p^a,K_67) ≥ 10^(−C_p p^(a/8))**
uniformly for reduced u, with a positive constant C_p depending only on p. The harmless L=O(a) and prefactor c_B are absorbed in C_p. This improves the high-depth exponent .19810 from the nine-letter stripped-grid bound, at the cost of a much larger absolute chronological constant. The r=6 row has H=60 and is useful at far smaller depth, exponent1/6. No claim that these beat exact metric scans at small a. For composite moduli the same theorem applies by choosing d=d0∏ p^max(0,ceil(a_p/r)−w_p) on the radical clock and checking M>1.

## Exact small replay
```js
const rows=[[1,1,2,3,4,5],[1,1,2,3,4,5,7],[1,2,3,5,7,8,11,13]];
for(const A of rows){
 let P=[1];for(const a of A){let Q=Array(P.length+a).fill(0);
 for(let i=0;i<P.length;i++){Q[i]+=P[i];Q[i+a]-=P[i]}P=Q}
 const B=P.reduce((s,c)=>s+Math.max(c,0),0);
 const positive=P.flatMap((c,i)=>Array(Math.max(c,0)).fill(i));
 const negative=P.flatMap((c,i)=>Array(Math.max(-c,0)).fill(i));
 if(B>8)throw Error("mass");
 for(let j=0;j<A.length;j++){
   let m=xs=>xs.reduce((s,i)=>s+BigInt(i)**BigInt(j),0n);
   if(m(positive)!==m(negative))throw Error("moment");
 }
 console.log(A,B,positive,negative);
}
```
Exact coefficient expansion and integer power sums were checked. No claim of an actual approximation to pi of the necessary quality.

## Historical connections
- [June lattice moment/Prouhet switch banks](https://github.com/eliottcassidy2000/math/commit/b7b2e1aca116b4ad6fa8bea3653fb6e4172ae59a): the root multiplicity is a real congruence budget rather than an exponent coincidence.
- [Five-symbol positional physical carry](https://github.com/eliottcassidy2000/math/commit/9f6c285ec51c3b1ec7437474b03f9eb1162600c0): keep the physical digit decoder and final compatibility rather than only a residue alphabet. Here the binary recurrence enforces that hidden final consistency.
- [Exact first and second decimal carry moment census](https://github.com/eliottcassidy2000/math/commit/13da18d469d9de51cda8ad0c3816eeff2dcbdf42): an ostensibly signed relation has a pointwise non-erasure property; here that permits finite reconstruction of a true period rather than a scalar moment alone.
- [Shared binary–ternary repunit prime retained by decimal synchronization](https://github.com/eliottcassidy2000/math/commit/3d4315c21640346e6633e72816b73e36c58b5069): the prime-power valuation and physical shift must be retained separately, exactly what determines d and M in our theorem.

A stronger finite horizon for binary recurrence P or a low-effective-mass annihilator beyond order eight might improve constants or exponent. The pi-specific approximant theorem remains missing.

## Much sharper order-eight linear clock via positive smoothing

Euclid's [sparse smoothing lemma through depth seven](https://github.com/eliottcassidy2000/math/commit/628252dfb8f9c035aeda9dbbd47d456c421aa75c) applies directly to the new order-eight product. Explicitly Q=P/(1-Z)^8 has degree G=50−8=42 and positive mass K=∏a=240240=2^4·3·5·7·11·13. Every odd prime other than5 has v_p(K)≤1, exactly as required by the lemma.

Choose Euclid's spaced-sampling parameter H_s=15 (distinct from the lcm H in the preceding proof). Then for the possible retained last differences s=6 and7, the respective upper bounds are
(32·240240·.12)/15^6 = 922521.6/11390625 <1/11,
(64·240240·.12)/15^7 =1845043.2/170859375 <1/11.
The small signed stencil has mass8 and therefore its value on two-digit clean tails is bounded by .96<1, so it lifts exactly before applying the positive smoothing. The minimal nilpotence depth loses at most one on Q by odd-prime LTE because K has no repeated relevant prime. Euclid's closed multiplication-by-ten phase argument applies unchanged. Thus whenever the **exact** nilpotence depth is eight at a stride d, a rational u/q has an outside digit by
L=[15·7+42+1]d+1 = 148d+1.
The distance to the clean Cantor set is consequently at least (2/9)10^(-148d-1). This eliminates the large lcm and extra log M in the earlier universal recurrence proof, with no condition on M after the lcm. The same positive-smoothing proof works at any stride d for which every p|q divides 10^d−1 and the minimal depth is eight. Choose the optimized p-adic stride in the general theorem; if its minimal depth is smaller, use Euclid's previous corresponding depth-two through seven estimates. This strengthens the fixed-prime eighth-root fence with an explicit practical constant.

Archive additions: [physical 1024 decimal carry retaining the shared repunit prime](https://github.com/eliottcassidy2000/math/commit/3d4315c21640346e6633e72816b73e36c58b5069), [physical five-way positional decoder](https://github.com/eliottcassidy2000/math/commit/9f6c285ec51c3b1ec7437474b03f9eb1162600c0), [quadratic carry-moment census](https://github.com/eliottcassidy2000/math/commit/13da18d469d9de51cda8ad0c3816eeff2dcbdf42). The fifth-order coefficient compression in the companion note and the eighth-order sparse polynomial are different routes to reducing the actual carry mass.
