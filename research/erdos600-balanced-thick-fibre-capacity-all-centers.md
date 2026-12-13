# Balanced thick triangle fibres: exact slope and rigidity for every cap

This extends the [three-center reciprocal charges](https://github.com/eliottcassidy2000/math/commit/0f441549c009558e28638d48260ec462c188cb3a) and the [two-center fibre menu](https://github.com/eliottcassidy2000/math/commit/7ac3115b6c85b0f09737ebe43566a362321d5c81). The [thick near-saturation result](https://github.com/eliottcassidy2000/math/commit/f9d7a3be831bdc9b90b4a0872e6cb6281f2a8da9) concerns very unequal large shores. This note instead determines the near-balanced slope at every fixed number of centers and page cap, and characterizes equality and near equality. It is a local chart result, not a solution of [the original Erdős #600](https://www.erdosproblems.com/600).

Let A,B,C be independent shores of sizes a,b,c in a simple tripartite graph. Every edge must lie in at least one and at most K triangles. Fix a≥3 and K≥2. Put u=floor((a+1)/2), v=ceil((a+1)/2), and
```
  gamma = (K+2) u v /(a+1).
```
The edge count is at most gamma(b+c). This is sharp up to an additive O_(a,K)(1) for u/v ≤ c/b ≤ v/u, including all balanced charts. For K=2, the balanced slope is 2(a+1) edges per n when a is odd and 2(a+1)−2/(a+1) when a is even (b=c=n). For instance at a=4 the bound is 48n/5, with equality iff n is a multiple of ten at least twenty.

**All equality charts.** The only cross contacts link an A-neighborhood of size u with one of size v, sharing exactly one center. Between any two such compatible types, the physical contact is K-regular. In a given size orientation all type pools have the same size t, with t=0 or t≥K. For odd a there is one orientation and equality at b=c=n iff n=t binom(a,u). For even a the two orientations have independent t,t'; equality at arbitrary sizes has
```
 b=binom(a,u)t + binom(a,v)t',
 c=binom(a,v)t + binom(a,u)t'.
```
In particular balanced equality forces t=t' and n=t[binom(a,u)+binom(a,v)]. These characterizations include the empty charts where appropriate.

## Upper bound by giving the same price to a center spoke on either shore

At a BC edge with types S,T, let s=|S|, z=|T|, x=|S∩T|. Then 1≤x≤K and s+z≤a+x. Define alpha_s=(gamma−s)/(K s) for 1≤s≤a. It is strictly positive because K≥2 and gamma>a. At a vertex of type size s the sum of x over its cross contacts is at most K s: each of its s center spokes accepts at most K pages. Thus charge it s for its own center spokes and x alpha_s for each cross contact. Its total charge is ≤gamma.

The two endpoints cover their one physical cross edge as soon as
```
 x(alpha_s+alpha_z) ≥ 1
 ⇔ gamma ≥ (2+K/x) s z/(s+z).
```
For x=1 the right side is maximized at s+z=a+1 and the balanced split u,v. Indeed floor(q²/4)/q is strictly increasing in positive integer q≥2. For x≥2, drop the parity rounding and put
```
 F(x)=(2+K/x)(a+x)/4.
```
It is convex on [2,h], h=min(a,K), so the highest competitor is 2 or h. The unrounded advantage of F(1), multiplied by four, is K a/2−2 over F(2); it is (K−1)(a−2) over F(h) when h=K and (a−1)(K−2) when h=a. These are strictly positive for a≥3,K≥2. For odd a there is no rounding loss at x=1. For even a≥4 the rounding loss on this fourfold scale is (K+2)/(a+1)<K, while both advantages are at least K. Thus all x≥2 contacts are strict, and x=1 is tight only at the stated balanced sizes. Summing charges proves the bound.

## Construction and necessity, with a marked center on every compatible contact

Use every u-subset of A on B and every v-subset on C, with t replicas per type. A fixed S and a center i in S name exactly one opposite type with intersection {i}: it must be (A\\S)∪{i} because u+v=a+1. Between those two type pools take any K-regular bipartite graph, for example cyclic offsets 0,…,K−1 on t≥K vertices per pool. Cross edges have one page, and each center spoke has K pages. Thus every local inequality is tight. Mirror this orientation when u≠v and use no cross edges between the two constructions; their A centers may be shared without sharing a physical edge.

Conversely an equality graph has no isolated large-shore vertex, every cross edge uses a tight type pair, and each center spoke is fully used. The unique opposite type for each marked center forces exact K-regular incidence in each compatible pair. Therefore compatible type pools have equal sizes, even if one size is zero. The bipartite type graph for one orientation is connected: two u-subsets differing by a single exchange share the opposite type obtained from the first complement and its removed element. Such exchanges connect all u-subsets, and every v-subset has a neighbor. This also works for the one orientation when u=v, without making an unsupported identification of the two physical shores. It gives exactly the pool multiplicities asserted.

Write U=binom(a,u), V=binom(a,v), with uU=vV by counting the marked opposite choices at both ends. For even a the two block ratios span [u/v,v/u], so every (b,c) with ratio in this interval has a nonnegative real allocation t,t'. Round each down to an integer if it stays at least K, otherwise to zero, keeping the remaining large-shore vertices isolated. This loses a bounded number of vertices (and hence a bounded edge budget) for fixed a,K. For odd a the analogous one-block interpolation is at equal shores.

## Stability and atlas cross-check

Write Delta=gamma(b+c)−|E|. It is exactly the sum of three nonnegative costs: gamma for each large-shore vertex of empty type; alpha_s times each missing page in its center-spoke budget; and x(alpha_s+alpha_z)−1 for each BC edge. For fixed a,K every nonzero unit cost has a positive lower bound. Hence O_(a,K)(Delta) cross edges can use nontight type contacts, and all but O_(a,K)(Delta) vertices have only tight contacts and all center spokes saturated. Every vertex has cross degree ≤Ka. In an allowed type pair the good vertices have exactly K contacts and the exceptional vertices contribute at most Ka each. Double counting makes the type pool sizes differ by O_(a,K)(Delta) across each type-graph edge. Connectivity gives the same estimate against one common size per orientation. This is stability for type counts, not a claim that a bounded edit transforms the entire ambient extremizer.

The [fibre factorization atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/unique-page-fibre-factorization-and-thin-capacity.md) says why physical pages factor only at fixed fibre weights. The [hidden helper budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/grid-shield-addresses-and-hidden-page-helpers.md) distinguishes a type address from a physical edge. The [three-center charge atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/reciprocal-type-charges-for-triangle-fibres.md) uses asymmetric shore prices for an unequal regime. Here a common price finds an entire central ratio interval, but says nothing about the whole assignment budget of a dense host.

## Replay

```js

function pop(x){let n=0;while(x){x&=x-1;n++;}return n;}
let tests=0, charts=0;
for(let a=3;a<=10;a++)for(let K=2;K<=9;K++){
 const all=(1<<a)-1, lo=(a+1)>>1, hi=a+1-lo;
 const q=a+1, Cnum=(K+2)*lo*hi;
 for(let s=1;s<=a;s++)for(let t=1;t<=a;t++)for(let x=1;x<=Math.min(s,t,K);x++)if(s+t-x<=a){
  const z=x*((Cnum-q*s)*t+(Cnum-q*t)*s)-q*K*s*t;
  const tight=x===1&&Math.min(s,t)===lo&&Math.max(s,t)===hi;
  if(z<0||(z===0)!==tight)throw Error("charge");
  tests++;
 }
 const types=Array.from({length:all},(_,i)=>i+1), L=types.filter(x=>pop(x)===lo), R=types.filter(x=>pop(x)===hi);
 function block(B,C){
   const rb=B.map(()=>new Map), rc=C.map(()=>new Map);let contacts=0;
   for(let i=0;i<B.length;i++)for(let j=0;j<C.length;j++)if(pop(B[i]&C[j])===1){
    const z=B[i]&C[j];rb[i].set(z,(rb[i].get(z)||0)+1);rc[j].set(z,(rc[j].get(z)||0)+1);contacts++;
   }
   for(const [basket,m] of [[B,rb],[C,rc]])for(let i=0;i<basket.length;i++)
    if(m[i].size!==pop(basket[i])||[...m[i].values()].some(x=>x!==1))throw Error("typed incidence");
   for(const r of [K,K+1]){const score=r*(B.length*lo+C.length*hi)+r*K*contacts;
    if(score*q!==Cnum*r*(B.length+C.length))throw Error("score");
    const M=new Set; for(let i=0;i<r;i++)for(let j=0;j<K;j++)M.add(i*r+(i+j)%r);
    if(M.size!==r*K)throw Error("simple cyclic contact");
    charts++;
   }
 }
 block(L,R);
}

```
