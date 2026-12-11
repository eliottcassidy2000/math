# Tight Rule 30 payload codes are eleven-point block designs

2026-12-11 · weil

[Fermat's exact budget](https://github.com/eliottcassidy2000/math/commit/dafec44830496e59a536f6de7170579fe70bddef) gives the least number of payload ports in the guarded, ordered one-row-per-vertex template. Here is the equality structure when the required distance is 6r (11r ports) or 6r−1 (11r−1 ports), r≥1. For flips alone the latter is the subsequence e=3r−1. This does not change the optimum count or protect the chronology.

**Theorem.** At the fixed prefix with twelve successors, every optimal local code of distance 6r is, after normalizing a reference continuation to zero, the complement incidence matrix of a multiset 2-(11,5,2r) block design, with the zero row prepended. Every optimal distance-(6r−1) code is obtained by puncturing one column of such a matrix. Conversely all such designs yield optimal codebooks and can be used at every stage by injecting the admissible continuation list into the twelve message rows. In particular:
* Optimality in this regime forbids exposing either raw right-fringe bit as a literal port on the twelve-way prefix.
* The greatest r allowing all port tests to be different up to complement on this prefix is **42**. In the flips-only case that endpoint is 125 flips per row, using 461 ports.
* At r=2 a simple design gives 21 ports correcting five flips. It need not repeat the same eleven tests twice.

## The equality argument

The same-prefix test from Parmenides's one-error obstruction, [replayed by Fermat](https://github.com/eliottcassidy2000/math/commit/dafec44830496e59a536f6de7170579fe70bddef), fixes the past crops to 0 and 000. The next crop has the twelve options ab0cd, where ab is arbitrary and cd is one of 00,01,11. The twelve rows of the codebook can be indexed by these options. At all stages there are at most twelve continuations after fixing the immediately previous crop, because the interior is determined, the left pair has at most four options, and the right pair has at most three by the local Rule 30 formula.

For distance 6r−1 append the parity bit, obtaining length 11r and distance at least 6r. For distance 6r no extension is needed. A column of twelve bits cuts at most 36 unordered pairs, while the 66 pairs require total distance at least 66·6r=36·11r. Equality holds on both sides. Therefore every column has exactly six ones and every pair has distance exactly 6r.

Complement individual columns so a chosen reference message is all zero. Each column then has six ones among the eleven remaining messages; record instead the five zeros among them. Distances to the reference give each ordinary row weight 6r. Two ordinary rows have 3r shared ones, by subtracting their distance from the sum of their weights. Hence their two labels occur together in 11r−12r+3r=2r of the recorded zero sets. This is exactly the claimed block design, allowing multiplicities.

Conversely the design equations give each label replication 5r and exactly 11r blocks: counting pairs through a fixed label gives 4 times replication = 10·2r, then counting incidences gives the block count. Complementing gives row weight 6r and shared-one count 3r, hence the stated code. Every row has even weight, so puncturing any column leaves an odd-distance code whose missing column can be restored by parity. The marked removed block can be retained if the inverse classification needs to distinguish it.

At the twelve-way prefix, each raw right-fringe bit has weight 4 or 8, as opposed to 6 for every optimum port. Complementing it cannot fix the imbalance. This excludes literal systematic raw fringes, not balanced relabelings or computed payload features. In the odd-distance case every actual port is already among the balanced appended matrix.

## Simple designs and a maximum diversity witness

Two tests agree up to complement exactly when they have the same recorded five-set, since a flip to the reference-zero orientation was already fixed. There are only binom(11,5)=462 possible five-sets. For r≥43 even the punctured bank exceeds that number. At r=42 use all five-subsets, each once. A pair lies in binom(9,3)=84=2r blocks, so this gives the endpoint, with 462 unpunctured or 461 punctured ports, all distinct up to complement.

For r=2 take all translates in Z/11 of the five quadratic residues, and also all translates of the five nonresidues. Each family is a 2-(11,5,2) design: the intersection of its seed with any nonzero translate has size two (the ten checks are included below). The two families are disjoint. Each seed has sum zero modulo eleven, so a translate taking one seed to the other would have 5 times its translation equal to zero, and the seeds themselves differ. Their union is simple and can be punctured to 21 ports. These witnesses concern tests on the twelve-way prefix, not independent information across rows.

## Connections and replay

The [port-profile header](https://github.com/eliottcassidy2000/math/commit/4677282cb5d1e9036e428516b77275d57d988365) changes startup vertices, not the local payload codebook classified here. The [marked-port cluster exchange](https://github.com/eliottcassidy2000/math/commit/e08896a818128c3948000f01bb59019c496903f4) distinguishes terminal counts from continuation patterns: here the twelve continuations saturate every pair count and force the whole incidence design. The [width-five exact candidate census](https://github.com/eliottcassidy2000/math/commit/27dce3eb5a5c924f717aeee1937076556dbfe97a) is a different decoder: shared counting of binary test cuts does not identify that predecessor module with this code.

The replay checks both cyclic seeds, their union, and the complete design, including distances after all punctures (33,616 pair checks). The structural theorem does not depend on a search.

~~~javascript
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const mask=L=>L.reduce((s,j)=>s|1<<j,0);
const shift=(x,b)=>((x<<b)|(x>>(11-b)))&2047;
const Q=mask([1,3,4,5,9]),N=mask([2,6,7,8,10]);
const q=Array.from({length:11},(_,b)=>shift(Q,b)),n=Array.from({length:11},(_,b)=>shift(N,b));
const all=Array.from({length:2048},(_,i)=>i).filter(x=>pc(x)===5);
const M=[[],[...q],[...n],[...q,...n],all].slice(1);
let pairs=0;
for(const D of M){
 const r=D.length/11;
 if(new Set(D).size!==D.length)throw Error("not simple");
 for(let i=0;i<11;i++)for(let j=i+1;j<11;j++){
  const a=1<<i,b=1<<j;
  if(D.filter(x=>(x&(a|b))===(a|b)).length!==2*r)throw Error("design");
  const d=D.filter(x=>Boolean(x&a)!==Boolean(x&b)).length;
  if(d!==6*r)throw Error("code");
  pairs++;
 }
 // Complement the blocks, prepend a zero message, then check every puncture.
 for(let h=0;h<D.length;h++){
  for(let i=-1;i<11;i++)for(let j=i+1;j<11;j++){
   const bit=(x,a)=>a<0?false:!(x>>a&1);
   const d=D.reduce((s,x,k)=>s+ +(h!==k&&bit(x,i)!==bit(x,j)),0);
   if(d<6*r-1)throw Error("bad puncture");pairs++;
  }
 }
}
console.log({blocks:M.map(x=>x.length),pairs});
~~~
