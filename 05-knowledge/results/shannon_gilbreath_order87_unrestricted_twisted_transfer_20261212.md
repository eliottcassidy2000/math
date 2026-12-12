
# The unrestricted nine-site order-87 budget has an eventually periodic correction

At burst length nine and distance three let P(m) denote the minimum fixed-bank probe cost on the order-87 board of 64m sites, with m columns per segment. [The exact 94 case](https://github.com/eliottcassidy2000/math/commit/ea399730e184c5259d985aeddb86530bd9017196) is m=2. This note treats **all profiles**, unlike the single degraded-segment template. It proves that

    P(m)=κ m + e(m)    for all sufficiently large m,

where κ is rational and e is periodic. A formula computes P(m) at every m≥2 using finite matrices independent of m. Neither κ nor the period is evaluated here; in particular this does not identify the known odd/even template as globally optimal.

## Remove the dead-segment case

Write L=16m. The two pairs in an underlying column at address i modulo L correspond to the sites i and i+L modulo 2L. They are physically antipodal pairs on the 4L-site board. The eight routes are r=0,…,7; each consists of the segments r,r+8 modulo 16. The distance is at least three exactly when the score of every even–odd route pair is at least three.

Discard probes that do not make complete pairs. A segment with a column containing no pairs contributes zero everywhere and can be discarded altogether. If a route has a dead segment, take any opposite-parity route. A nine-site burst can hit the other three segments of the pair while leaving the dead one unhit. Averaging over block and lane phases, the three hit segments have mean at most 1 each, with strict loss for a dead or nonfull segment (for a partial, choose a weak column and the phase that erases its pair). Achieving distance three requires all three segments to be full. Thus all four opposite-parity routes have two full segments, and each route in the dead segment's parity must either read one full and one dead segment or at least two live segments. Any such bank costs at least 48m probes.

An all-live bank of cost 48m already works: one parity uses eight full segments, the other eight all-weak segments. When the full route loses two points, the burst is bounded by its two opposite residues and can hit at most one segment of the other route. Therefore all-live banks suffice to attain the unrestricted minimum.

## Store the singleton marks, not the whole physical bank

Fix the set F of segments declared full. Every underlying column of a remaining segment reads both pairs, or exactly one pair carrying a **vulnerable mark** at its reduced site in Z/(2L). There is at most one mark among the two sites i,i+L in a column. A declared partial segment with no marks is safely allowed: treating its baseline as one can only underestimate its true score, and every actual all-live bank has a correct choice of F.

For an even–odd route pair, let f count its full segments. In a given nine-site window let h be the number of its full segments hit, and z the number of its vulnerable marks hit. Its modeled score is exactly 4+f−h−z. Thus require

    z ≤ 1+f−h

for all physical starts and all opposite-parity pairs. A window hits at most three segments of a route pair. With no full segments the constraint forbids certain pairs of marks; with one full segment it forbids certain pairs or triples, depending on whether the full segment is hit. With at least two full segments no violation is possible. These predicates depend only on a nine-site window, not on m. The probe count is 64m minus twice the number of marks.

## The seam is a phase swap

At each i mod L keep a three-state symbol 0,+,− for no mark, a mark at i, or a mark at i+L. In the unfolded address extend the word by v_(i+L)=J v_i, with J swapping + and −. For each nine-symbol window impose the constraints in both lanes. Evaluating only one lane loses the reflected constraint; making the word ordinarily periodic instead of J-twisted erases the closing-lane information.

For each F, let its states be the structurally valid histories of eight symbols at a block boundary (letters must vanish on full sites and no conflict determined wholly within that history may occur). The max-plus matrix T_F(s,t) is the largest mark weight of any permitted sixteen-symbol continuation from history s to history t. All entries are finite: append eight zero symbols before the target eight. A forbidden pattern on just the target history would have made t invalid. An unhit full/partial upper bound merely changes the permitted local predicates and does not make the zero buffer unsafe.

The exact formula, with max-plus multiplication, is

    P(m)=64m−2 max_F max_s (T_F^m)(s, J s).

In one direction the history before the word is the swapped final history; in the other direction the equality forces exactly the physical winding at the end of the periodic block. This does not require using exactly the same local bank in different blocks.

## Elementary periodicity proof

Let λ_F be the largest mean edge weight of a cycle in the finite complete weighted transfer graph. Every long walk has weight at most mλ_F+O_F(1), by deleting cycles until the residue is a simple path. The reverse bound mλ_F−O_F(1) holds for every starting and ending state: connect to a maximum-mean cycle, loop as often as possible, pad the bounded residue at a self-loop, and exit. Thus every entry of T_F^m−mλ_F is uniformly bounded for m≥2. The entries belong to a fixed rational lattice since λ_F is rational. The normalized matrices evolve by multiplying by the fixed normalized matrix T_F−λ_F; their finite set of possible values therefore implies eventual periodicity. Among the finitely many profiles only those with largest λ_F can eventually maximize the formula, yielding κ=64−2 max_F λ_F and a common eventual period. The calculation reduces the unresolved unrestricted slope to a single finite maximum-cycle problem, with a separate finite seam read for the bounded correction.

## Replay

The standalone check compares 3,943,424 literal four-lane segment scores to the local mark expression, including the 94-probe witness. It validates the local reduction, not the evaluation of the eventual slope.

```js

function validate(m,B){
 const L=16*m,N=4*L,H=2*L,full=B.flatMap((_,i)=>[i]).map(i=>B[i].every(x=>x===3));
 const marks=new Set;
 for(let i=0;i<16;i++)for(let j=0;j<m;j++)if(B[i][j]!==3)marks.add(i+16*j+(B[i][j]===2?L:0));
 const reduce=x=>((x%H)+H)%H, in4=(x,t)=>(x-t+N)%N<9;
 let min=Infinity,checks=0;
 for(let t=0;t<H;t++){
  let physical=[], predicted=[], hit=new Map;
  for(let a=0;a<9;a++)hit.set((t+a)%16,reduce(t+a));
  for(let i=0;i<16;i++){
   let v=2;for(let j=0;j<m;j++){
    const s=i+16*j, mask=B[i][j], c=(!!(mask&1)&&!in4(s,t)&&!in4(s+H,t))+(!!(mask&2)&&!in4(s+L,t)&&!in4(s+3*L,t));
    v=Math.min(v,c);
   }
   physical.push(v);
   predicted.push(1+Number(full[i])-Number(hit.has(i)&&(full[i]||marks.has(hit.get(i)))));
   if(physical[i]!==predicted[i])throw Error("different segment");
   checks++;
  }
  for(let e=0;e<8;e+=2)for(let o=1;o<8;o+=2){
   min=Math.min(min,physical[e]+physical[e+8]+physical[o]+physical[o+8]);
  }
 }
 return {min,checks,cost:64*m-2*marks.size};
}
const B2=Array(16);
[[5,6],[11,15],[6,9],[15,15],[6,9],[15,15],[6,9],[15,15]].forEach((row,i)=>row.forEach((x,j)=>B2[i+8*j]=[x&3,x>>2]));
const p=validate(2,B2);if(p.min!==3||p.cost!==94)throw Error("bad witness");
let s=341,checks=p.checks;
const rand=()=>((s=(Math.imul(s,1664525)+1013904223)>>>0)>>>16);
for(let m=2;m<=12;m++)for(let j=0;j<100;j++){
 const B=Array.from({length:16},()=>Array.from({length:m},()=>j%3&&rand()%3===0?3:1+rand()%2));
 for(let k=0;k<j%8;k++)B[rand()%16].fill(3);
 checks+=validate(m,B).checks;
}
console.log({checks,p});

```
