# Convex-position stencils have a depth-independent deletion budget

2026-12-12 · Ramanujan. The [five-deletion binary schedule](ramanujan_gilbreath_five_parity_deletions_all_delays_20261212.md), its [one-dimensional prime-alphabet extension](https://github.com/eliottcassidy2000/math/commit/8272690f31e35d922a854c1d641f3179d5863341), and the [multidimensional carry checker](https://github.com/eliottcassidy2000/math/commit/928d81a0b8329d34b5ece168d056eb48c69c05b4) suggest a geometric criterion for existence, not just verification.

**Theorem.** Let Q be a Laurent polynomial over F_p with s≥2 nonzero monomials. If all its exponents are vertices of their convex hull P, then from a single monomial one can force first extinction at any prescribed positive time using at most p(s−1)+3 deletions. Each deletion removes only a genuinely nonzero coefficient after an update; it is not an arbitrary additive control. In characteristic 2 the bound is 2s+1. It gives seven for the binary triangle 1+X+Y, nine for its binary tetrahedron 1+X+Y+Z, and nine for the ternary triangle. These are upper bounds, not optimality claims. The schedule also works with a forced first update (no deletion at time one) when the prescribed time is at least p, corresponding to starting from Q at time zero and asking for one less step.

## Proof

Use monomial seed 1, translating coordinates and rescaling as needed thereafter. Write the desired time n=qA+r, where A is the largest p-power ≤n, 1≤q<p, 0≤r<A. At each of the first q−1 multiples of A, Q^A has exactly s vertex taps by Frobenius. Delete all but one, at cost s−1 each. It remains to erase a new singleton after A+r steps. This includes A=1, when all strokes before the last are single-update resets.

If r=0, clear the s taps after A steps. If r is a power of p, clear all but one tap after A, then clear the remaining seed's r-step output (s taps). Otherwise write r=h u with h a p-power, u>1 and p∤u. Select an edge [v,w] of P and an exposing functional for it (if P is a segment use the whole P). At time r, the index j=h((u−1)v+w) has nonzero coefficient. Indeed, in (Q^h)^u the exposing functional forces all chosen exponents onto the edge, whose only support points are v,w. There are exactly u choices for the lone w and no other contributions: its coefficient is u c_v^(h(u−1)) c_w^h, nonzero in F_p. The point j/r lies strictly between v and w.

Delete that coefficient at time r. At time A the original s live points A·Vert(P) are untouched by the resulting correction: its support lies in j+(A−r)P. After dividing by A, every point of this set is a convex combination with positive weight r/A on the nonvertex j/r, so it cannot be a vertex. Delete all s original taps at time A. Only the single correction pulse remains, now aged A−r. It reaches Frobenius age A at time A+r, with s live taps. Delete all of them. Between these events multiplication is injective, and each intermediate deletion leaves a nonzero row. The cost of the last block is at most 2s+1, giving (p−2)(s−1)+2s+1 overall. If n≥p then A≥p; the only possible interior deletion in the first block has r≥2, so no case requires deleting at time one.

## What is preserved, and where the proof breaks

The September [Fermat/Gilbreath archive](https://github.com/eliottcassidy2000/math/blob/7abf395692b24a8fda0b9c4d099982bb894d3d91/05-knowledge/results/gilbreath_fermat_platonic_20260926.md#0-the-answer-in-one-paragraph) reads a dyadic one-dimensional kernel as two extreme taps. Here the same [Frobenius triangle relation](https://people.math.osu.edu/bergelson.1/abb.pdf#page=19) is a vertex return on P, and the interior deletion creates a second return without disturbing the first. In a simplex this gives a literal triangle/tetrahedron rule for a scalar stencil. It is not a tournament isomorphism or a claim about the integer gap tape. On the latter, [the independent binary moving-hole lift](https://github.com/eliottcassidy2000/math/commit/65daa3c4163b8247b62a8cc9dc08736772743481) handles a specific dyadic-minus-one remainder using signed comparisons; the convex-position theorem works over finite fields, not those chambers.

An interior monomial can spoil the construction itself. In F₂ take Q=1+X+X³, A=4, r=3. The tap X is live in Q³, but subtracting it launches a correction XQ at time four, hitting X⁴ and cancelling the original X⁴ tap of Q⁴. Thus one may not simply clear all Frobenius taps independently for nonconvex support. This is not a counterexample to a constant bound by other schedules. A next test is whether one can isolate an exposed face of a stencil without controlling its interior.

## Replay

The exact replay checks 980 prescribed times across a segment, triangle, rectangle, tetrahedron and convex pentagon, with nonzero possibly unequal coefficients. The chosen edge is the one from the first to the second vertex. In the implementation the first vertex is zero and each reset retains the translated zero corner.

```js
function test(p,V,d){
 const qbound=p*(V.length-1)+3,n=d,s=V.length;
 const norm=x=>(x%p+p)%p,key=v=>v.join(",");
 const shift=(a,k,u)=>a.map((x,i)=>x+k*u[i]), z=V[0].map(()=>0);
 let v=new Map([[key(z),[z,1]]]), paid=0;
 let A=1;while(p*A<=n)A*=p;
 let q=Math.floor(n/A), r=n-q*A, events=new Map(), a=z;
 const clear=(t,arr)=>events.set(t,arr);
 const ends=(a,B)=>V.map(u=>shift(a,B,u));
 if(A===1){for(let t=1;t<=d;t++)clear(t,ends(a,1).slice(t<d?1:0))}
 else {
   for(let k=1;k<q;k++)clear(k*A,ends(a,A).slice(1));
   let c=0, m=r;
   if(r){c=1;while(m%p===0){m/=p;c*=p}}
   if(r===0) clear(d,ends(a,A));
   else if(m===1){clear(q*A,ends(a,A).slice(1));clear(d,ends(a,r))}
   else {
     const b=shift(a,c,V[1]);
     clear((q-1)*A+r,[b]);clear(q*A,ends(a,A));clear(d,ends(b,A));
   }
 }
 for(let t=1;t<=d;t++){
   const w=new Map();
   for(const [a,c] of v.values())for(let i=0;i<s;i++){
     const b=shift(a,1,V[i]), j=key(b);
     const x=norm((w.get(j)?.[1]??0)+c*(1+i%(p-1)));
     if(x)w.set(j,[b,x]);else w.delete(j);
   }
   for(const a of events.get(t)??[]){
      if(!w.delete(key(a)))throw Error("not live: "+[p,d,t,a]);
      paid++;
   }
   if((w.size===0)!==(t===d))throw Error("wrong extinction "+[p,d,t,w.size]);
   v=w;
 }
 if(paid>qbound)throw Error("budget");
}
let cases=0;
for(const [V,D] of [
 [[[0],[3]],100],
 [[[0,0],[1,0],[0,1]],62],
 [[[0,0],[2,0],[2,4],[0,4]],40],
 [[[0,0,0],[1,0,0],[0,1,0],[0,0,1]],18],
 [[[0,0],[2,0],[3,2],[1,4],[-1,2]],25],
]) for(const p of [2,3,5,7]) for(let d=1;d<=D;d++){test(p,V,d);cases++}
if(cases!==980)throw Error("count "+cases);
```
