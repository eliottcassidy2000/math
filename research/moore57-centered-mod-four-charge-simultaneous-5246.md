# Centered mod-four charges select one Moore-57 factor for two margins

**Conditional theorem.** In any pair of spanning 29-factors covering a degree-57 Moore graph, one factor simultaneously has expansion at least 587/134 and at least **5,246 crossings** for all smaller shores of size ≥301. One factor simultaneously meets [Fermat’s stronger proportional bound 548/125](https://github.com/eliottcassidy2000/math/blob/ad778aa2fe916febb4c31f184886f1bbb6ae4928/research/fermat-moore57-signed-residue-expansion-548-over-125.md) and the slightly weaker floor **5,244**. These are two tradeoffs, not a claim that the same factor meets both maxima. Existence is still open.

The new step over [the 5,228 floor](moore57-complementary-factors-uniform-expansion.md) and [the all-shore envelope](https://github.com/eliottcassidy2000/math/blob/6f1a81d6ab74f814a2af98bca44651fe85eeb7a5/research/moore57-complementary-factor-quantitative-expansion-and-cut-profile.md) is to **center the bad-cut residuals by a multiple of four**, rather than only center their real means. A second lattice-variance correction on a single shore weeds out small shores before comparing the two margins.

## Mixed-cut charge

Use N=3250 and adjacency A with eigenvalues 57,7,−8. Let x,y be shore signs with nonnegative means a,b, z=xy, u=(7I−A)x, v=(7I−A)y, w=(A+8I)z. Counting (+,+) neighbors gives w_i ≡ z_i+u_i+v_i mod 4, as in Fermat's proof. Add any constant multiples of four to u and v, choosing them to minimize the magnitude of their resulting means. Call their residual mean magnitudes m(a)=dist(50a,4ℤ), m(b).

The pointwise bound on the shifted vectors is
```
w_i² + 2z_i w_i + u_shift,i² + v_shift,i² ≥ 3.
```
If z_iw_i≡1 mod 4 its first two terms are already ≥3, because (t−1)(t+3)≥0 on that class. Otherwise those terms are ≥−1, but one shifted even residual has magnitude at least two.

Write E_x=N(7+50a²)−xᵀAx, E_y similarly, and E_z=zᵀ(A+8I)z; all nonnegative. Spectral decomposition gives ||u_shift||²=15E_x+Nm(a)² and likewise for y; also ||w||²≤65E_z. Thus
```
E_x+E_y+E_z ≥ N(3−m(a)²−m(b)²)/67.
```
Now charge a cut of size c in a factor, with sign mean a, by
```
Q(s,c) = 8c/N + 50a² + m(a)²/67,       a=1−2s/N.
```
The two-cut product identity says the sum of charges must be at least 35+3/67, since every common crossing is paid by at least one factor. This applies to two different kinds of offending cuts without changing the factor.

A cut violating proportional target h in {587/134,548/125} has a<(h+3)/25 from c≥(22−s/65)s. On this range, 50a²+m(a)²/67≤4ha: for a≤1/10 use m(a)≤50a, otherwise use m(a)≤2 and 50a≤2(h+3). Its charge is therefore <4h.

## Single-shore residue bound and exact finite range

For the indicator p of an s-vertex shore, center the vector (7I−A)p. Its entries are integers plus s/65, its mean is zero, and its squared norm is 15 times the slack of the full-graph Laplacian bound. The integer square bound at this fractional mean is N r(65−r)/65² where r=s mod 65: the nearest centered values straddling zero attain the lower convex envelope. Subtract the maximum 28s missing edges and round up to the parity of s. This proves the lower bound L(s) computed below on the factor cut.

For every s≥301 for which c≤5245 remains possible after L(s), Q(s,c)<(35+3/67)/2. For c≤5243, the stronger Q(s,c)<35+3/67−4(548/125) holds instead. In the first case, both proportional and floor violations have charge below half. In the second case, the mixed and floor-floor pairs still contradict the sum; the proportional-proportional pair is excluded by Fermat's linked bound. This proves both simultaneous selections.

```js
const N=3250n, D=15n*65n**2n*N, half=2348n*N*N;
const md=(x,m)=>((x%m)+m)%m;
const ceil=(a,b)=>(a+b-1n)/b;
function check(K,strong){
 let cases=0;
 for(let s=301n;s<=N/2n;s++){
  let r=s%65n;
  let L=ceil((50n*s*(N-s)-28n*s*N)*15n*65n**2n+N**2n*r*(65n-r),D);
  L+=md(s-L,2n);
  let k=K-md(K-s,2n);
  if(k<L)continue;
  let a=N-2n*s, b=(50n*a)%(4n*N);
  if(b>2n*N)b=4n*N-b;
  let C=1072n*N*k+6700n*a*a+2n*b*b;
  if(strong ? 125n*C >= (2n*125n*2348n-548n*536n)*N*N : C>=half)
    throw Error('charge at '+s);
  cases++;
 }
 return cases;
}
console.log(check(5245n,false),check(5243n,true));
```

The integer replay uses 494 and 493 candidate sizes respectively, out of 1,325 possible shore sizes. No assumption is made about the attainability of the lower envelope. This says nothing about existence of the parent graph or improvements to the already exact fault-read count.
