# Frobenius acts on the actual 64-mask seam cube
December 12, 2026. [Euler's sharp discriminant-gap note](euler_tournament_five_chord_hexagon_four_port_cubic_catalan_gap_20261212.md) found six directions at infinity for the exceptional equation 4s⁶−27t⁶=4, with Galois group S₃×C₂ and a third fixed-point moment of 20. The comparison with [the marked seam cube](heraclitus_catalan_seam_metagraph_64_27_marked_bridges_20261212.md) can be made at the level of the six **coordinates**, not just that moment. It gives a different quotient of the 64 masks, with exactly 13 orbits.

## A literal match of permutation actions

Write the six directions as ε√3/α_i, where α_i run over the three roots of x³−2 and ε∈{+1,−1}. Their splitting field is the compositum of the S₃ splitting field of x³−2 and Q(√3); the first field's only quadratic subfield is Q(√−3), so the factors act independently. Equivalently the six directions identify the cubic labels by taking squares, and the sign cover is supplied by the independent quadratic field.

Match the three opposite seam pairs to cubic labels i, and in each pair mark its doubled role by + and its singleton role by −. The S₃ relabels all three pairs at once. The quadratic involution swaps the two roles in all three pairs. This is a permutation of the six bit **positions**, not the operation of replacing heavy by light. With those meanings it is the actual permutation representation on the six directions at infinity, so the full mask cube carries that arithmetic action. It is not a claim that role-swapping leaves physical seam cost invariant.

Under S₃ alone a mask is a multiset of three pair values chosen from neither, doubled only, singleton only, both: there are 20 such reports. The role swap interchanges the middle two pair values and fixes six of those 20 multisets, giving 13 full Galois orbits. Their numbers by Hamming weight 0,…,6 are (1,1,3,3,3,1,1). In contrast the other involution, global heavy/light complement, gives the ten reports discussed earlier; the two involutions are distinct.

## What Frobenius fixes

At primes other than 2 and 3, σ is the cubic splitting permutation and η is the sign of (3/p). A mask is fixed just when its values are constant on each cycle of the induced six-coordinate permutation. The fixed-mask polynomial by weight is ∏_cycles (1+z^{length}).

| Cubic split pattern | η | Coordinate cycle lengths | Fixed masks | Fixed exceptional masks in the marked doubled sheet | Example prime |
| --- | --- | --- | ---: | ---: | ---: |
| Fully split | + | 1,1,1,1,1,1 | 64 | 6 | 109 |
| Fully split | − | 2,2,2 | 8 | 0 | 31 |
| Linear × quadratic | + | 1,1,2,2 | 16 | 2 | 11 |
| Linear × quadratic | − | 2,2,2 | 8 | 0 | 5 |
| Irreducible | + | 3,3 | 4 | 0 | 13 |
| Irreducible | − | 6 | 2 | 0 | 7 |

The fixed exceptional masks here are the nonempty proper subsets of the doubled sheet, i.e. the masks that can underprice for a sufficiently large population ratio. When η=−, Frobenius sends that sheet to the singleton sheet, so no such nonempty mask is fixed. When η=+, the proper nonempty invariant subsets of three labels number 6,2,0 for the three split types. Thus the marked failure family is not Galois invariant: it is preserved by exactly the index-two subgroup fixing √3. This tells us precisely what mark would be needed to interpret “which seam role was heavy” in the arithmetic picture.

By [Chebotarev](https://www.jmilne.org/math/CourseNotes/ANT300.pdf#page=148), the densities for fixed-mask counts 64,16,8,4,2 are respectively 1/12, 1/4, 1/3, 1/6, 1/6. The mean is 13, consistent with Burnside. A fixed marked exceptional mask exists at a set of primes of density 1/3. These are densities of explicitly defined finite masks, not a local solvability statement for the sextic or a new Catalan proof.

## Replay

```js
const P=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]], M=Array.from({length:64},(_,i)=>i);
const pop=x=>x?1+pop(x&(x-1)):0;
const act=(m,g,e)=>Array.from({length:6},(_,i)=>m>>i&1?(1<<(2*g[i>>1]+((i&1)^e))):0).reduce((a,b)=>a|b,0);
const bad=m=>!(m&42)&&[1,2].includes(pop(m));
const images=[],avg=Array(7).fill(0),checks=new Map();
for(const g of P)for(let e=0;e<2;e++){
 const k=g.filter((x,i)=>x===i).length+':'+e, a=Array(7).fill(0);
 for(const m of M)if(act(m,g,e)===m)a[pop(m)]++;
 const v=[a.reduce((s,x)=>s+x,0),M.filter(m=>bad(m)&&act(m,g,e)===m).length];
 if(checks.has(k)&&String(checks.get(k))!==String(v))throw Error('class');
 checks.set(k,v);a.forEach((x,i)=>avg[i]+=x);images.push(m=>act(m,g,e));
}
const H=new Set(M.map(m=>Math.min(...images.map(g=>g(m)))));
if(H.size!==13||String(avg.map(x=>x/12))!=='1,1,3,3,3,1,1')throw Error('orbits');
const primes=Array.from({length:300},(_,i)=>i+5).filter(p=>Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d));
const examples={};for(const p of primes){
 const a=Array.from({length:p},(_,i)=>i),k=a.filter(x=>(x**3-2)%p===0).length+':'+(a.some(x=>x*x%p===3)?0:1);
 if(examples[k]===undefined)examples[k]=p;
}
console.log({orbits:H.size,shells:avg.map(x=>x/12),classes:[...checks],examples});
```
