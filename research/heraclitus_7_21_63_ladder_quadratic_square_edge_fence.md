# The 7, 21, 63 reciprocity ladder: square edges and two prime clocks

Let a_i=(7·3^i−1)/2 and b_i=a_i+1. Then a_i+b_i=7·3^i, and the formal signed steps a↦3a+1 and b↦3b−1 give the next rung. These are not always eligible edges of the shortcut Collatz maps; the [old reciprocity ray](https://github.com/eliottcassidy2000/math/blob/cc2c7cf6feffdaf1fc58e78018ab6b5cc16c179c/research/collatz-reciprocity-ray-exact-dyadic-clock.md) retains the actual parity guards. We keep two different meanings of square-sum: the integer a_i²+b_i² on a rung, and the standard square-sum graph on the ladder's entries, with adjacency when x+y is a perfect square.

## A graph with no short multiplicative range of edges

If i<j, put m=j−i and A_m=7(3^m+1)/2. The four potential cross-rung sums are 3^i A_m−1, 3^i A_m (twice), and 3^i A_m+1.

- The first is never square because it is −1 mod 7.
- The two middle sums are never square: for m odd, v₂(A_m)=1, and for m even, v₇(A_m)=1. In the latter case 3^m≡−1 mod 7 would require m≡3 mod 6, which is odd.
- For the upper-upper sum, m odd would give A_m≡2 mod 4 and an impossibility mod 4. For even m, A_m≡3 or 7 mod 8 (according as m≡2 or 0 mod 4). If i is odd the sum is 2 or 6 mod 8. Thus **only upper-upper edges b_i–b_j with i,j both even** can exist. Within a rung the sum has odd 7-valuation, so no rung is itself an edge.

There is a finite exact test at each even spacing m. Since y²=3^i A_m+1 is even, y is even; y−1 and y+1 are positive coprime odd factors. The entire 3^i goes to one factor, so there must be a unitary divisor d of A_m (gcd(d,A_m/d)=1) with
\[
 |3^i d-A_m/d|=2.
\]
Conversely this equation gives an actual edge (take the average of the odd factors). It also works for i=0. At m=2, A_m=35 and d∈{1,5,7,35}, the only even i with an edge is i=0 (5 and 7, y=6), giving **4–32**. Thus it has infinitely many valid integer rungs as context, but it is not an edge 3–4 or 31–32 and not the earlier inverse Collatz double square join.

**New separation:** for i>=24, any edge b_i–b_j must satisfy j>i²/4. More generally along any edges with i→∞,
\[
 \liminf \frac{j}{i^2}\ \ge\ \frac{2\log3}{\log28}=0.6593906738\ldots .
\]
No assertion that infinitely many edges exist, or that 4–32 is the only edge.

Proof, first a coarse fence for even i>=6. With epsilon=±1 the unitary test gives A_m=3^i d²+2epsilon d and hence 3^i divides 7−4epsilon d, which is nonzero. Write A=3^i. From A_m>=A(d−1)² we get d<=1+sqrt(A_m/A). If m<=3i−4, then A_m/A<=(7/2)(A²/81+1/A); using sqrt(A²/81+1/A)<=A/9+1 gives d<3+2A/9. Now 7+4d<19+8A/9<A, impossible. Therefore m>=3i−2 and j>=4i−2.

To amplify, use the same kind of rounding guard as in [the Beal repunit calculation](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Beals-conjecture-and-primes-of-order-three-December-14-2026/paper.pdf#page=39), but at 3-adic precision. Put F_k(A)=sum_{l=0}^k binom(1/2,l)(7A/2)^l and D_k=2^{3k−1}, k>=1. For l>=1 the coefficients are (-1)^{l−1} Cat_{l−1}·7^l/2^{3l−1}. The binomial identity through degree k means F_k(A)^2≡1+7A/2 mod A^{k+1} at 3. Since y²=1+7(A+3^j)/2, the square-root sign gives y≡±F_k(A) mod 3^{min(j,(k+1)i)}: both y and F_k are units, so of the two factors y±F_k only one can be divisible by 3. This is a congruence after multiplying by the dyadic integer denominator D_k.

For A>=9, the terms of F_k increase in magnitude with backwards ratio at most 8/(7A), including the constant. The top term therefore gives
\[
 |F_k(A)|\ge(7/8)^k A^k,\qquad
 D_k|F_k(A)|\le 2·28^k A^k.
\]
The second inequality uses Cat_{k−1}<=4^{k−1}. Meanwhile y<3·3^{j/2}. Whenever |F_k(A)|>y and 4·28^k A^k<3^{min(j,(k+1)i)}, the congruence would require a nonzero integer of absolute value strictly smaller than its modulus to vanish.

If 4i−2<=j<5i, use k=3 and min(j,4i)>=4i−2; both bounds hold at i>=24. If 5i<=j<=i²/4, take k=floor(j/(2i))+2, so k+1<=j/i, ki−j/2>=i and k<=i/4 for i>=24. Then |F_k(A)|/y>(7/8)^k A/3>1 and 4·28^k<A, giving the contradiction. For any fixed c<2 log3/log28 the same choices work for all sufficiently large i with j<=ci²: k<=ci/2+2, so 4·28^k/A→0, while A(7/8)^k/3→infinity. This proves the advertised liminf. The powers 4 and 28 in this proof come from amplifying a square root with an exact dyadic denominator, not from an orbit-length estimate.

## Zsigmondy: a prime clock for differences, not for every term

The rung norm Q_i=a_i²+b_i²=(49·9^i+1)/2 starts 25,221,1985. Primes dividing it are 1 mod 4 because Q_i is a primitive sum of two squares; it is odd and neither 3 nor 7 divides it. This 25=3²+4² is the actual Pythagorean overlap, not a square-sum graph edge (3+4=7).

For p not in {2,3,7} we have exactly
\[
p\mid Q_{i+m}-Q_i \iff \operatorname{ord}_p(9)\mid m,\qquad
p\mid (a_{i+m}+b_{i+m})-(a_i+b_i)\iff\operatorname{ord}_p(3)\mid m.
\]
The first valuation is v_p(9^m−1). If r=ord_p(9) divides m, it is v_p(9^r−1)+v_p(m/r). The exact difference formulas are Q_{i+m}−Q_i=49·9^i(9^m−1)/2 and the sum difference =7·3^i(3^m−1). Thus a prime with ord_p(3)=2m sees the raw sums as opposite, nonzero phases but identifies their norms, at every rung i. [Bang–Zsigmondy](https://zenodo.org/records/2131326) applied to 3^{2m}−1 gives such an informative odd prime at every m>=2 **except m=3**: at m=3 the only candidate from 3³+1=28 is 7, which is zero in every raw sum; m=1 has no odd candidate from 3+1=4. At m=3 a *same*-phase clock still exists (p=13 has order three). At m=2, p=5 is the first genuine sign-folding prime: 7 and 63 are opposite residues, Q_0 and Q_2 both vanish, and Q_1=221 is 1 mod 5. This clock is for **phase differences**, not a claim that each individual Q_i has a primitive prime. It extends the older [63→728→91 marked odd-run Zsigmondy transfer](https://github.com/eliottcassidy2000/math/blob/182fe1ce5fff53ed1fb392b566caba773b184671/05-knowledge/results/collatz_stopping_zsigmondy_cycle_sieve_20261209/README.md), where 7 is instead fresh in 3^6−1 after a genuine orbit packet.

## Chan–Pak: 63 is the first realizable rung, but not the same reading

The [Chan–Pak problem](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) counts actual directed Hamiltonian paths, not labels or norm values. The [archived complete small-count argument](https://github.com/eliottcassidy2000/math/blob/c06e8a27bc925d9623515884246916001014c3b3/01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md) excludes 7 and 21 and realizes 63 on eight vertices. Ordered strong-component joins multiply path counts, so adjoining an ordered block of r−2 directed triangles to a 63 tournament realizes every 7·3^r for r>=2. The archived [two-chronological-path certificate](https://github.com/eliottcassidy2000/math/blob/c06e8a27bc925d9623515884246916001014c3b3/05-knowledge/results/chanpak_collatz_exact_addresses_20261114/READOUT_63.md) gives the whole realizable ladder a uniform bound of two chronological paths by pasting the certificates; exact cost two is claimed at 63 only. Any realization has exactly one SCC whose count carries the prime 7, and that count must already contain at least 3². So multiplying by a triangle cannot repair 7 or 21 starting from either, but it propagates the first physically realized 7-bearing core. The two dropped states are distinct: the square graph rejects every odd rung even far beyond 21, whereas the tournament count realizes all r>=2. This is an exact nontransfer, not a proof of the broader path-count conjecture.

Exact finite replay: through rung 180 the induced square-sum graph has just 4–32; this is a finite check, not a global classification. A BigInt replay is included below.
```js
function isqrt(n){
 if(n<2n)return n;
 let r=1n<<BigInt((n.toString(2).length+1)>>1);
 for(;;){let q=(r+n/r)>>1n;if(q>=r)return r;r=q;}
}
const a=Array.from({length:181},(_,i)=>(7n*3n**BigInt(i)+1n)/2n), edges=[];
for(let i=0;i<a.length;i++)for(let j=i;j<a.length;j++)for(let s=0;s<=2;s++){
 if(i===j&&s!==1)continue;
 const x=a[i]+a[j]-BigInt(s), r=isqrt(x);
 if(r*r===x)edges.push([i,j,s,r.toString()]);
}
if(JSON.stringify(edges)!=='[[0,2,0,"6"]]')throw Error("wrong edge census");
```
