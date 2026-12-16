# Three separated slabs give the sharp square-root cubic repair threshold

**Frozen distinct-slot theorem.** Prescribe integer Newton moments through degree r plus integer quotas on named intervals of b slots. Let k designated repair intervals of common length L have starts pairwise at least ρb apart, for fixed k,r,ρ. They can omit a sufficiently small fixed fraction of sites each; other intervals may omit arbitrarily many. Suppose a joint fractional assignment realizes all targets and has margin μ on the allowed sites in the designated intervals alone. Put m=ceil(r/k). Exact distinct-slot realization follows if

    μL ≥ C [log(2L) + (b/L)^m + (b/L)^r/b].

The exponent m/(m+1) is necessary in the general forbidden-site model. In particular for r=k=3 the margin bound is O(log(2L)/L + b/L² + b²/L⁴); since the condition already needs L on the square-root scale, the last term contributes no new exponent. This improves the sharp cubic exponent from two slabs' 2/3 to three slabs' 1/2. The general upper exponent is max(m/(m+1),(r−1)/(r+1)); when r≤2m+1 this agrees with the obstruction. No claim that the upper exponent is sharp otherwise, or that the frozen subset is realized by primes.

## Joint jets and the integral remainder

This begins from [Erdős's exact two-slab repair](https://github.com/eliottcassidy2000/math/blob/d83ea161579c47ebc84a5a3670c0f937049484d2/research/gilbreath-two-separated-repair-slabs-sharp-newton-exponent.md), not the sum of k independent one-slab budgets. Assign to each center a_s either floor(r/k) or ceil(r/k) positive jet orders, totaling r. A polynomial modulo constants is uniquely determined by these jets: its derivative has at least r roots counted with multiplicity if all jets vanish. Normalizing the centers by b makes the inverse uniform by compactness and separation.

Set δ=L/b. For the polynomial realizing one unit order-j centered jet at a_s, subtract its constant separately in each interval and divide the resulting feature by δ^j. On its own interval it tends to t^j, with t the normalized in-interval coordinate. On any other interval its lowest possible power is one greater than the count of jets assigned there. Thus at δ→0 the only possible off-slab terms are maximal jets evaluated on slabs with the smaller count; all coefficients remain bounded. Restrict first to the maximal-count slabs, then to the smaller-count slabs, and include the k count functions: the limit feature Gram has no kernel. At positive δ a zero combination would be a polynomial constant on a real interval, again forcing all the coefficients to vanish. The uniform positive bound survives discretizing the grids and deleting a sufficiently small fraction in each slab.

Reserve finitely many disjoint radix banks in the corresponding slabs, using [the distinct-slot primitive-grade switches](https://github.com/eliottcassidy2000/math/blob/99f2a300886d17db1ae9ab1718197cdca803438f/research/contracted-newton-zonotope-exact-distinct-subset-saturation.md). A grade-j bank pays any integer amplitude O(b^j) using O(log(2L)+(b/L)^j) slots. Its higher grade-h contribution in local coordinates is bounded by O(L^(h−j)|amplitude|), by using a single sign and dilations up to a fixed fraction of L. In every individual bank each switch preserves its slab quota. Reserving all these banks and the cleanup below is a change of at most O(total reserved slots) in the bounded features. Inverse-Gram refitting on the free slots costs that total divided by L in maximum change, preserving the margin and all quotas. Separate cumulative rounding in each slab produces a moment error O(b^j) at global grade j by summation by parts; the integral quota makes the prefix error zero at slab boundaries, so the same bound holds even with arbitrary other frozen intervals.

Normalize grade j errors by b^j. A local order-j amplitude A in the slab beginning at integer a has leading global column A binom(a,h−j) in grade h≥j, by binomial translation. Divide this component by b^h. Paying each nearest integer local amplitude gives new normalized error O(δ||E||+1/b), uniformly: the normalized leading columns tend to the invertible transpose jet matrix, the overspill from higher local moments is O(δ||E||), and rounding the amplitudes costs O(1/b). Repeat r times with independent reserved copies to leave normalized error O(δ^r+1/b). When δ is not small, the one-slab exact bank suffices directly with O(log(2L)) slots because b/L is bounded. In the small-δ case the final error in grade j is O(L^j+b^(j−1)). One cleanup slab pays that error in increasing grades; paying a lower grade induces at most O(L^j+b^(j−1)) in grade j as well. Its reserve cost is O(log(2L)+1+(b/L)^r/b), which is included in the theorem. No slot is reused. In the cubic case this last cleanup is essential to the proof: the three first-order impulse columns alone have index |(a_1−a_0)(a_2−a_0)(a_2−a_1)|/2 in Newton coordinates (provided the centers are distinct), not index one.

## Lower bound

Fix k,r. Place all repair centers at distinct fixed integer multiples of D, separated from a distant allowed pair {0,D} of quota one, with D a large power of two. Allow clean half-full repair slabs and give each distant site weight 1/2. All quotas and binomial targets are integral if L is divisible by a fixed sufficiently large power of two: the distant binomial terms are even in positive degree through r, and Pascal summation shows the parity of each degree-j interval sum vanishes when start and end agree modulo that power of two (binomial parity). Freeze all other slots.

Test the polynomial with derivative P′(x)=∏_(s=1)^k (x−a_s)^(m−1). Its degree is K=k(m−1)+1≤r. The distant pair forces moment motion Ω(D^K), since the derivative has constant sign and size comparable to D^(K−1) on [0,D]. On each slab P oscillates by O(D^(K−m)L^m). Its fixed count therefore permits at most O(D^(K−m)L^(m+1)) adjustment. Summing over the fixed number of slabs forces L^(m+1) ≳ D^m. For r=k=3 this polynomial is just x: even three clean half-full windows cannot fix a sufficiently distant first-moment choice below the square-root scale.

## Exact finite replay

The local binomial translation and three-center index are checked with BigInt over 2,300 triples and 11,500 translated offsets. This replay does not replace the uniform saturation proof.

```js

const bin=(a,j)=>{let v=1n;for(let k=1n;k<=BigInt(j);k++)v=v*(a-k+1n)/k;return v};
const det=(a,b,c)=> a[0]*(b[1]*c[2]-b[2]*c[1])-b[0]*(a[1]*c[2]-a[2]*c[1])+c[0]*(a[1]*b[2]-a[2]*b[1]);
let checks=0;
for(let a=0n;a<25n;a++)for(let b=a+1n;b<25n;b++)for(let c=b+1n;c<25n;c++){
 const col=x=>[1n,x,bin(x,2)];
 if(det(col(a),col(b),col(c))!==(b-a)*(c-a)*(c-b)/2n)throw Error('Vandermonde');
 for(let x of [0n,1n,2n,7n,19n]){
  for(let j=1;j<=3;j++)if(bin(a+x,j)-bin(a,j)!==Array.from({length:j},(_,k)=>bin(a,j-1-k)*bin(x,k+1)).reduce((p,q)=>p+q,0n))throw Error('translation');
  checks++;
 }
}
console.log({checks});
```
