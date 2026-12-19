# Rank-one pullback correction: all precision profiles

2026-12-19. Ordinary DVR lattices only; neither Frobenius descent nor absolute-shtuka construction.

[Heraclitus's two-pullback exact sequence](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6bab945297b7f95ba20c73220ecc4c2582ad39c9/research/heraclitus-two-pullback-clipped-defect-correction.md) identifies the correction lost by separate clipped Smith lists. Here is a complete classification of the possible correction curves when the first map has rank one. The [missed-interaction atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/README.md) suggests retaining the mixed component, not simply its two separate marginals.

Let O be a DVR with uniformizer π. Choose a Smith basis in which the first constraint is F(x,z)=π^a x, a≥0. Set H=G restricted to ker F, J=im H, and g=G(1,0). Write O^s/J as a sum of O/(π^{b_i}) with b_i=∞ denoting a free summand. In this basis let v_i be the valuation of the ith coordinate of [g], with zero coordinates assigned ∞. Let d(h) be the length of the comparison image at precision h in Heraclitus's sequence. Then

    d(h) = max(0, max_i { min(h,b_i) - v_i - max(0,h-a) }).

Indeed, the first congruence leaves x in π^{max(0,h−a)}O. Modulo J and π^h, its image is cyclic on π^{max(0,h−a)}[g]. The annihilator of a tuple is the intersection of the coordinate annihilators, so its exponent is their maximum, not their sum.

**Exact classification with freely chosen second target.** A nonnegative integer sequence d on h≥0 occurs for fixed a if and only if d(0)=0, its increments before and up to a lie in {0,1}, and its increments after a lie in {−1,0}. These conditions include eventual constancy. Each coordinate function has these properties, hence so does their maximum. Conversely, for each h with d(h)>0 prescribe one summand with b=h and v=min(a,h)−d(h). Its coordinate graph attains d(h) at h and is everywhere bounded by d: it is constant between h and a, rises with slope one to the left of that interval wherever positive, and falls with slope minus one to the right wherever positive. These are exactly the steepest slopes allowed by the target curve. Only finitely many such summands are required: choose them through a point H₀≥a where d has become constant. If its final value is positive, also use the free summand with v=a−d(H₀); it attains the constant tail and lies under d everywhere. All finite summands can be realized with a diagonal H having entries π^b, all free summands with zero H-row, independently of the chosen g.

**A single read decides global additivity.** The correction vanishes at all precisions iff d(a)=0. This does not mean that d(a) reconstructs the curve. At a=3, a single b=2 coordinate with v=0 gives d(1),…,d(5)=(1,2,2,1,0); b=4 with v=1 gives (0,1,2,2,1), then 0. Keeping H=diag(π²,π⁴) fixed and placing g in the respective coordinate realizes both examples with the same F, H and peak. Thus one precision suffices for a yes/no comparison, but not its loss ledger.

**Replay.** 2,100 explicit cyclic-image counts over residue rings and 12,381 admissible profile realizations (finite controlled tests; the proof is uniform).

```js
const pm=(x)=>Math.max(0,x);
const tent=(a,b,v,h)=>pm(Math.min(h,b)-pm(h-a)-v);
let direct=0, profiles=0;
for(const p of [2,3])for(let a=0;a<=4;a++)for(let h=1;h<=5;h++)
for(const b of [0,1,2,3,4,5,Infinity])for(let v=0;v<=5;v++){
 const q=p**h, mod=p**Math.min(h,b), S=new Set();
 for(let x=0;x<q;x++)if((x*p**a)%q===0)S.add((x*p**v)%mod);
 if(S.size!==p**tent(a,b,v,h))throw Error("direct");
 direct++;
}
for(let a=0;a<=8;a++)for(let word=0;word<4096;word++){
 const f=[0];
 for(let h=1;h<=12;h++){
  const inc=(word>>(h-1))&1;
  f.push(f[h-1]+(h<=a?inc:-inc));
 }
 if(Math.min(...f)<0)continue;
 const coords=f.flatMap((u,h)=>u===0?[]:[[h,Math.min(h,a)-u]]);
 if(f[12])coords.push([Infinity,a-f[12]]);
 for(let h=0;h<=18;h++){
  const got=Math.max(0,...coords.map(([b,v])=>tent(a,b,v,h)));
  if(got!==f[Math.min(12,h)])throw Error([a,word,h]);
 }
 profiles++;
}
console.log({direct,profiles});
```
