# Cubic reflection charts realize arbitrary voltages: the one-dimensional obstruction

In the [cubic bank-dependent cyclic lift](https://github.com/eliottcassidy2000/math/commit/8e74bfd994802b2516abb1ca99156a4123bf7a0d), a new rail edge has a voltage of the form s a_r−u b_b plus its carry. This looks like a severe restriction on edge voltages. In fact, **over Q the cubic bank variables span the entire cycle-voltage space up to a vertex gauge**. Over an odd finite field the exact rank loss is either zero or one, determined by a single multiplicative holonomy test. It follows, for example, that a short-word-free honeycomb clock can go from girth six directly to girth 22 by one bank-dependent translation lift, not just by the globally scalar-affine construction.

This is about a cubic endpoint-sum certificate for [Erdős #19](https://conjectures.io/problems/erdos19-erdos-19). It does not claim that the analogous rank defect is at most one for larger uniformities.

## 1. The invisible flow has only one possible amplitude per hub

Orient all graph edges from the red bank to the blue bank and index rails by 0,1,2 with s=(−1,0,1), u=(1,−1,0). The contact graph G is connected and its three rails are disjoint perfect matchings. Work in a field of characteristic different from 2. Two edge-voltage vectors give isomorphic covers by translation of the coordinates at each vertex when they differ by a vertex coboundary. Their cycle readouts identify the quotient F^E / δF^V with the dual of the space of currents of zero divergence.

The adjustable bank part of the voltage on edge e is s_e a_r−u_e b_b. A current I annihilating it must have zero divergence and zero first rail moment at every vertex. At red hubs its three currents are proportional to r=(1,−2,1); at blue hubs they are proportional to b=(1,1,−2). This follows by solving the two independent linear equations for three coordinates. All entries of both spanning vectors are units.

Write the local proportionality factor as t_v. Across a type-i edge from red to blue the current agrees exactly when

    t_blue = μ_i t_red,   with μ = (1,−2,(−2)^−1).

So a value at one hub propagates uniquely around the connected graph. Either it is forced to vanish by a cycle with nontrivial multiplicative return, or there is a one-dimensional family of invisible currents. In the latter case every nonzero invisible current uses **all** edges. Thus the bank voltage map in the quotient has rank |E|−|V|+1, or that rank minus one exactly when every cycle has multiplicative return 1. Prescribed constant carries just translate the resulting affine space.

Over Q an alternating cycle using rails 0 and 1 has return a nonzero power of −2, not 1. Therefore the rank is full. Over F_p for odd p, the exact test reduces to whether (−2)^κ=1, where κ is the positive gcd of the signed type-1 minus type-2 counts on closed walks. The gcd is positive because the 0–1 alternating cycles supply nonzero counts. In the good-prime case, provided the CRT prime is fresh, **every** cyclic p-voltage cover of G can be realized in the reflection lift up to a vertex gauge, not just one that avoids the shortest cycles.

For a connected circulant base with contact shifts (δ_0,δ_1,δ_2) mod M, put α=δ_1−δ_0 and β=δ_2−δ_0. Any signed counts (x,y) of the two relative rail moves can be realized, and they return exactly when αx+βy≡0. Thus κ=gcd(M,α+β): setting t=x−y, the equation is αt+(α+β)y≡0, and gcd(α,gcd(M,α+β))=1 by connectedness. This gives an exact finite-field exception criterion without listing cycles.

A useful short-word corollary does not need the exceptional-prime test. A non-edge-neutral closed walk of length L<|E| cannot have identically zero adjustable voltage modulo p>L: its current is nonzero mod p but has proper support. Therefore one may eliminate any finite band of such walks at once with the usual greedy field-value avoidance. This goes beyond the general 3g short-walk criterion on bases whose first edge-neutral word occurs later.

## 2. The honeycomb clock has abelian girth exactly 22

Take M=128 and shifts (38,39,50), a translate of {0,1,12}, with sum −1 mod M. This is a valid saturated reflection chart: in the standard rails one takes f_+=50 and g_+=39 for the nonzero red and blue offsets, their negatives on the opposite rails, and the wrap gives the first shift. The difference 1 connects the clock. For multisets of at most ten terms all sums of {0,1,12} are between 0 and 120, and the two multiplicities are uniquely read in base 12. Thus a closed word shorter than 22 has balanced counts across the two directions.

A cyclically nonbacktracking length-four word cannot be balanced. At length six a balanced word must use all three types once in each parity, and once the first two consecutive types are given its only possible continuation is

    a b c a b c

with c the third type. Thus the graph has girth six, and any path of two consecutive edges lies in at most one six-cycle. This is the local hexagonal-tiling constraint, derived in the finite chart.

The abelian girth counts the shortest cyclically nonbacktracking closed walk having zero net current on every edge, following [Friedman–Izsak–Silberman](https://arxiv.org/abs/1511.03678). Such a walk of length less than 22 would use at most ten distinct edges, each at least twice. Its support has minimum degree two and cannot be a single cycle (nonbacktracking on a cycle preserves direction). It therefore contains two distinct cycles. Those cannot be edge-disjoint because each has at least six edges; two distinct intersecting cycles with a shared edge contain a theta subgraph (use a path leaving one cycle and returning to it in the other). If the three theta paths have total length at most ten, its three even cycle lengths are at least six and sum to at most twenty. The only possibilities are (6,6,6) or (6,6,8). In either case two hexagons share at least two consecutive edges, which was ruled out. This proves the lower bound 22 without enumerating words.

The 22-word 0101201210210102102012 from the [scalar-affine ceiling](https://github.com/eliottcassidy2000/math/commit/ac83430bfe1b5d7d9daccc39554fa8081f800381) really is edge-neutral on this honeycomb clock (the replay checks its signed physical edge currents). So the abelian girth is exactly 22. Here κ=gcd(128,13)=1; all fresh primes p>3 have full voltage rank. Choosing a sufficiently large fresh prime and avoiding all nonneutral closed walks below 22 gives a one-step connected cyclic reflection lift of exact girth 22. The length-six voltages are nonzero, which ensures connectedness of that prime lift. The neutral length-22 return cannot be removed by *any* translation lift of this particular base, and after excluding all shorter returns its lift is a simple cycle. Higher girth requires changing the base or iterating the lift, not tuning this one voltage assignment.

## Replay and archive draws

The replay checks the circulant holonomy criterion on 1,992 field/clock choices and confirms the neutral length-22 word uses exactly eleven physical edges with zero current on each.

* [Parallel bitplanes](https://github.com/eliottcassidy2000/math/commit/b96f4bb6b554d3ea95e23422d325f0a209f6a9ee) suggested distinguishing edge information lost at one hub from the constraints after propagation.
* [Mahler/Lonely Runner arc split](https://github.com/eliottcassidy2000/math/blob/cd2163b8cafc98dd3f3bafc123de0461dcc24cd6/05-knowledge/results/mahler_lonely_runner_65_cut_clock_20261130/README.md) suggested keeping both sides of the seam when testing whether a signed current is visible.
* [Trace-one Bose repunit charts](https://github.com/eliottcassidy2000/math/commit/c3dabbbc7d6edc8f2250e14e9fb707ff78791edf) suggested extracting the generator of the scalar clock as a gcd rather than assuming local permutations make the whole carrier transparent.

```js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const mod=(x,p)=>(x%p+p)%p;
const inv=(x,p)=>{for(let i=1;i<p;i++)if(mod(x*i,p)===1)return i;throw Error("unit");};
let cases=0;
for(let M=4;M<=16;M+=2)for(let a=1;a<M;a++)for(let b=1;b<M;b++)if(a!==b&&gcd(gcd(a,b),M)===1)for(const p of [3,5,7,11]){
 const d=gcd(M,a+b),mu=[1,p-2,inv(p-2,p)],sh=[0,a,b];
 const v=Array(2*M).fill(0),Q=[0];v[0]=1;let inconsistent=false;
 for(let i=0;i<Q.length;i++)for(let j=0;j<3;j++){
  const x=Q[i],red=x<M,y=red?mod(x+sh[j],M)+M:mod(x-M-sh[j],M);
  const label=mod(v[x]*(red?mu[j]:inv(mu[j],p)),p);
  if(!v[y]){v[y]=label;Q.push(y);}else if(v[y]!==label)inconsistent=true;
 }
 let target=1;for(let i=0;i<d;i++)target=mod(target*(p-2),p);
 if(Q.length!==2*M||inconsistent!==(target!==1))throw Error("holonomy");
 cases++;
}
const w="0101201210210102102012",C=new Map(),M=128;
let x=0;
for(let i=0;i<w.length;i++){
 const c=+w[i],s=i%2?-1:1,k=[38,39,50][c];
 const y=mod(x+s*k,M);
 const e=(s>0?x:y)+":"+c;
 C.set(e,(C.get(e)||0)+s);x=y;
}
if(x||[...C.values()].some(y=>y))throw Error("neutral 22");
console.log([cases,C.size]);
```
