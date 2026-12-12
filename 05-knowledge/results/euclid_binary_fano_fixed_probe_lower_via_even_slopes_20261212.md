# A binary Fano fixed-bank lower bound from even-slope cylinders

For an unknown hyperplane in (Z/2^E)^3, E≥2, a fixed bank of primitive depth probes costs between 6·2^(E−2) and 7·2^(E−2). More structurally, **at most one residue direction can contain fewer than 2^(E−2) probes**. The lower bound improves the direct incidence factor 14/3 to 6. The upper bound uses Fano matching and [Riemann's transverse-curve mechanism](https://github.com/eliottcassidy2000/math/blob/b9654a58ac6ad42a86a9dcb7ba0e3ffacf885dca/05-knowledge/results/riemann_wild_hyperplane_fixed_transverse_probe_curves_20261212.md). The known exact budget is 6 at E=2 and 14 at E=3. This gives 24–28 at E=4; it does not settle that exact value.

## Even-slope covering lemma

Let q=2^d. Cover (Z/q)^2 by red affine graphs α=c+2uβ and blue affine graphs β=c'+2vα. Then at least one color uses at least q graphs.

Induct on d, with q=1 trivial. Red graphs each lie in exactly one parity class for α; blue graphs each lie in exactly one parity class for β. If both colors have fewer than q graphs, choose an α parity with fewer than q/2 red graphs and a β parity with fewer than q/2 blue graphs. Restrict to that quadrant and replace α,β by their halved differences from those parities. The graphs still have even slopes, so the smaller square is not covered by induction. This does not assume disjoint graphs within either family.

## Application to a fixed bank

Set q=2^(E−2). At every hyperplane H modulo 2^(E−1), the bank directions incident to it must span its residue plane. Otherwise perturb the final digit of its functional by a linear form zero on all incident bank reductions but nonzero on the plane. All incident probes keep exactly the same final membership answers, and all nonincident probes already have shorter depths. This gives two indistinguishable top hyperplanes.

Take any two distinct Fano directions a,b. Their span is a residue plane with three directions. Every lift of that plane modulo 2^(E−1) must contain a bank point from a or b, or it sees only the third direction. Choose ambient coordinates sending a,b to the first two axis lines. Functionals of those lifted planes are (2α,2β,1) with α,β∈Z/q. A bank point of direction a can be written (1,2u,2w), whose incidence condition is the red even-slope graph α=−w−2uβ. Direction b gives blue graphs. The lemma says at least one of a,b has q queries (or more). Since the pair was arbitrary, six of the seven directions have at least q.

Nonprimitive probes carry truncated information from primitive probes and can be replaced by them for the purpose of the bound.

## A Fano-matched upper bank

Match the seven residue directions with their incident Fano planes, one each; this is possible by Hall's theorem on the regular incidence graph. For each y choose a direction z spanning its matched plane with y, and probe ỹ+2k z̃, for all k modulo q. For every other plane through y, its row functional evaluates z to a unit, so the q probes give an incident point to every lift of that plane modulo 2^(E−1). Thus each lifted plane sees at least two base directions, because exactly one is matched to it. The span condition separates not only two final-digit lifts but also earlier differences: lift the common prefix to level E−1, then an incident spanning direction sees a nonzero value in the first differing digit. This gives the claimed fixed 7q reads.

Literal signature replay at E=2,3,4,5 separates all 28,112,448,1792 primitive functional classes respectively using this Fano-matched bank.

```js
function replay(E){
 const Q=2**(E-2), N=2**(E-1), M=2*N;
 const L=Array.from({length:7},(_,i)=>[i+1&1,(i+1)>>1&1,(i+1)>>2&1]),dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
 const used=new Set(),chosen=[];
 function match(i){if(i===7)return true;for(let h=0;h<7;h++)if(!used.has(h)&&dot(L[i],L[h])%2===0){used.add(h);chosen.push(h);if(match(i+1))return true;chosen.pop();used.delete(h);}return false;}
 if(!match(0))throw Error("Fano matching");
 const B=[];
 for(let j=0;j<7;j++){const y=L[j],z=L.find(x=>x!==y&&dot(x,L[chosen[j]])%2===0);
  for(let k=0;k<Q;k++)B.push(y.map((e,i)=>(e+2*k*z[i])%N));
 }
 let n=0;const S=new Set();
 for(let a=0;a<M;a++)for(let b=0;b<M;b++)for(let c=0;c<M;c++){
  const h=[a,b,c];if(h.find(x=>x&1)!==1)continue;
  const sig=B.map(x=>{let s=dot(h,x),v=0;while(v<E&&s%2===0){s/=2;v++;}return v;}).join(",");
  if(S.has(sig))throw Error("collision");S.add(sig);n++;
 }
 return {E,Q,chosen,bank:B.length,checked:n};
}
console.log([2,3,4,5].map(replay));
```
