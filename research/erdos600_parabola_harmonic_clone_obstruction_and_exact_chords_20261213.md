# A cap-one parabola host where bounded-copy lifts miss a large same-order repair

The [pure bisection ledger](https://github.com/eliottcassidy2000/math/commit/f8b9359abd21bc85ad5bd1645a80d516af01da5d) separates adjacency expansion from the triangle syndrome. The [balanced quotient lifts](https://github.com/eliottcassidy2000/abstract-structures/blob/311277b4f29f3dcb801893c150830f674981fb38/abstract-concepts/erdos600-balanced-two-colouring-clone-gain.md) can make bounded copies work when a suitable quotient exists. This explicit family shows a different possibility: exact harmonic mixing suppresses *all bounded copies*, while a same-order nonprojected move gains asymptotically one sixth of the original edges. This is a test family, not a claim that it contains exact extremizers for [Erdős #600](https://www.erdosproblems.com/600).

## Host and exact Fourier spectrum

Let p be odd prime, V=F_p², and a_t=(t,t²). Use three copies A,B,C of V. Join A_x to B_(x+a_t), B_x to C_(x+a_t), and A_x to C_(x+2a_t), for every x,t. A triangle would need a_u+a_v=2a_t, hence u=t+h,v=t−h and 2h²=0, so u=v=t. Every edge has exactly one page. The degree is 2p, there are n=3p² vertices and m=3p³ edges.

For the Fourier character (u,v) of V let s=Σ_t e_p(ut+vt²), t₂=Σ_t e_p(2ut+2vt²). The adjacency acts on the three layers by a Hermitian block with upper off-diagonal entries s,t₂,s. At (0,0) its eigenvalues are 2p,−p,−p. At v=0,u≠0 the block vanishes. For v≠0 both complex entries have modulus √p, and the normalized phase s² overline(t₂)/p^(3/2) is η·χ(2v), where χ is the quadratic character and η is the unit normalized Gauss sum of t². Completing the square cancels the u-term in the product. The Gauss sum has magnitude √p by the substitution (a,b)→(a+b,a−b) in its squared norm; conjugation multiplies it by χ(−1). Thus it is real for p≡1 mod 4 and imaginary for p≡3 mod 4. The characteristic polynomial is λ³−3pλ−2 Re(s² overline(t₂)). Both signs occur in the real case as v changes. Consequently the largest adjacency eigenvalue on the complement of constants is exactly 2√p for p≡1 mod 4 and √(3p) for p≡3 mod 4.

## Why any bounded-copy projection misses the gain

Allow arbitrary independent fibres w_z∈{0,…,M} with Σ_z w_z=n and arbitrary contacts, but insist that new edges project to old edges. Even without a page rule the score is at most Σ_(uv old) w_u w_v. Writing x=w−1, regularity cancels the linear term and x is orthogonal to constants. Thus the gain is at most λ₂ ||x||²/2 ≤ λ₂ n(M−1)/2. At any fixed M this is o(p³), even with the full local thick-fibre menu.

## The exact repair with unchanged short rails

Keep all old edges. Add chords only from A to C. Fix h≠0. For a slope t, the proposed family of chords from A_x to C_(x+2a_t+(0,2h²)) has exactly two already-existing B witnesses, with short slopes t−h and t+h. A specific old short edge with slope w can be used by this addition only when t=w−h or t=w+h. Choose t from a maximum independent set in the p-cycle with step 2h, of size (p−1)/2. Then each old short edge receives at most one extra page. Old long chords are unaffected; new ones have two pages, since a triangle uses only one long chord. This adds exactly p²(p−1)/2 edges at the same order.

The number is optimal **among additions of long chords alone**. Any nonold A–C chord has at most two B witnesses: its two short slopes must have the given midpoint and solve one quadratic in their difference. A new chord eligible to be covered must have two, since a single witness occurs only at the old chord. Each such new chord uses two of the p old short edges at its A endpoint, each of which has only one spare page. This gives the ceiling floor(p/2) per A vertex, attained above. To match just this repair by any projection of old edges requires

    M − 1 ≥ (p−1)/(3 λ₂),

so the maximum fibre size would have to diverge at least on the √p scale. The contrast identifies a limitation of bounded-copy global quotient strategies, not a negative result for genuinely thick assignments or for unrestricted #600.

## A quotient obstruction after deleting spoiled pages

Suppose one deletes whole old triangles, retaining m′ edges, to obtain a host with two proper three-colorings whose nine joint class sizes have total deviation L from n/9. The [balanced quotient theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/311277b4f29f3dcb801893c150830f674981fb38/abstract-concepts/erdos600-balanced-two-colouring-clone-gain.md) constructs a projected cap-two graph with at least 10m′/9−4ΔL edges, where Δ≤2p. That construction keeps at most two copies of each original label, even after trimming. On a deficit it pads isolates, which can be parked at unused labels (there are at least as many unused labels as the deficit). It is therefore also a bounded projection of the full parabola host. Comparing with the spectral bound for M=2 gives

    m − m′ ≥ m/10 − (9/20)n λ₂ − (18/5)Δ L.

This abstract transfer already forces a loss of at least (1/10−o(1)) when L=o(n). On this particular arithmetic graph the separate Fourier blocks sharpen that to **(1/3−o(1))**. Under a nearly uniform joint label on the nine cells, two random vertices conflict in at least one coloring with probability 1/3+1/3−1/9+o(1)=5/9+o(1). Equal-layer pairs make up one third of all pairs, and even if every equal-layer pair conflicts, the conditional conflict fraction between distinct layers is at least (5/9−1/3)/(2/3)+o(1)=1/3+o(1). Each actual inter-layer edge set samples the corresponding pair distribution to o(1): the nontrivial singular values of the bipartite shift matrix are at most √p, so the discrepancy on an ordered pair of joint label classes is at most √p times the geometric mean of their sizes. There are only nine labels per shore. Every conflicting edge is deleted before the two colorings are proper, so the bound holds even before paying to remove its entire old triangle. This does not preclude other quotient types or establish the absence of such quotients on actual extremizers. It shows that “few spoiled pages” cannot be a general principle for high-degree, well-mixed cap-one hosts.

## Replay

```js
const ck=(x,s)=>{if(!x)throw Error(s)};
for(const p of [3,5,7,11,13,17]){
 const Q=p*p, mod=x=>(x%p+p)%p,id=(x,y)=>mod(x)*p+mod(y);
 const V=Array.from({length:3*Q},()=>new Set()),edges=[];
 const add=(a,b)=>{V[a].add(b);V[b].add(a);edges.push([a,b])};
 const step=(x,t,h=0)=>id(Math.floor(x/p)+t,x%p+t*t+h);
 for(let x=0;x<Q;x++)for(let t=0;t<p;t++){
  add(x,Q+step(x,t));add(Q+x,2*Q+step(x,t));add(x,2*Q+id(Math.floor(x/p)+2*t,x%p+2*t*t));
 }
 const pages=(i,j)=>[...V[i]].filter(z=>V[j].has(z)).length;
 ck(edges.length===3*p**3&&edges.every(([a,b])=>pages(a,b)===1),"initial cap");
 const old=edges.length,T=Array.from({length:(p-1)/2},(_,i)=>4*i%p);
 for(let x=0;x<Q;x++)for(const t of T)
  add(x,2*Q+id(Math.floor(x/p)+2*t,x%p+2*t*t+2));
 ck(edges.length-old===Q*(p-1)/2&&edges.every(([a,b],i)=>{
  const c=pages(a,b);return i<old?c>=1&&c<=2:c===2;
 }),"same-order improvement");
 const tau=2*Math.PI/p;
 for(let v=1;v<p;v++)for(let u=0;u<p;u++){
  function sum(a,b){let x=0,y=0;for(let t=0;t<p;t++){
   const z=tau*mod(a*t+b*t*t);x+=Math.cos(z);y+=Math.sin(z);
  }return [x,y]}
  const [x,y]=sum(u,v),[u2,v2]=sum(2*u,2*v);
  const h=((x*x-y*y)*u2+2*x*y*v2)/p**1.5;
  ck(Math.abs(x*x+y*y-p)<1e-8&&Math.abs(u2*u2+v2*v2-p)<1e-8,"Gauss size");
  ck(p%4===1?Math.abs(Math.abs(h)-1)<1e-8:Math.abs(h)<1e-8,"Fourier phase");
 }
}

```
