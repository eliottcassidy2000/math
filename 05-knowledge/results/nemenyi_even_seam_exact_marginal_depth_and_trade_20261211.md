# Exact marginal depth and minimum invisible trade on an even seam

**Proved.** An r-port seam whose reports use even subsets has its entire histogram determined by its joint marginals through order **floor(r/2)**, and this is sharp. Below that depth, the smallest invisible integer trade replaces exactly **2^t reports on each side** when marginals through order t are retained. It can be realized by legal even-subgraph banks at a root of a class-1 K_(r+1) for every odd r≥3, while preserving any prescribed positive minimum edge coverage. This extends the [four-state three-port and five-port collision](https://app.slack.com/archives/C0CR5PHT4LR/p1797021164724429).

## How many marked ports determine the histogram?

Write E={x∈{0,1}^r : Σx_i=0 mod 2}. A histogram is an integer function on E. Its order-t marginals are the counts for each pattern on every chosen set of at most t ports, including the bank size at order zero. By finite inclusion–exclusion these counts are equivalent to the Walsh coefficients

    Ĥ(T)=Σ_(x∈E) H(x)(−1)^(Σ_(i∈T)x_i),   |T|≤t.

On E, the characters for T and its complement are identical. There are no other identifications: if a nonempty proper symmetric difference T△U were trivial, test it on a two-port vector with one member inside and one outside that difference. Thus the 2^(r−1) distinct characters indexed by complement classes form a basis by ordinary character orthogonality. Each has a representative of size at most floor(r/2). This proves reconstruction and gives an exact inverse (divide the character sum by 2^(r−1)). For t<floor(r/2), the visible dimension is `Σ_(j=0)^t binom(r,j)`, since no two such small representatives can be complements. If r is even, at the last level each middle-size pair contributes only one additional coefficient.

## Exact integral cost of losing the final mark

Cancel common reports between any two different histograms that have the same t-marginals. Extend their difference Δ by zero to the full binary cube. A nonzero integer array on any binary cube, all of whose marginals through t vanish, has positive mass at least 2^t. For t=0 this follows from integer coefficients and total zero. For t>0 choose a coordinate on which two points of its support differ. Both restrictions in that coordinate are nonzero. Each has all order-(t−1) marginals zero, by using the corresponding charts with the chosen coordinate appended. The induction pays 2^(t−1) on each side of that coordinate. The negative mass equals the positive mass by total zero, so this is a lower bound on each histogram's trade size, including possible repeated reports.

For equality take t+1 disjoint pairs of ports, possible exactly when r≥2(t+1). Independently fill both ports of a pair or neither, and leave spare ports absent. Put the 2^t even selection patterns in one histogram and the 2^t odd selection patterns in the other. Every set of at most t observed ports touches at most t selected pairs, hence leaves one free pair bit and sees the same marginals. Selecting one port from each pair distinguishes the two sides. Every report pattern is an even subset regardless of the parity of the number of selected pairs.

At odd r a literal realization uses the standard matching-factor coloring of K_(r+1): assign one root port to each matching factor, and use the union of the factors in a report pattern. The union has even degree and exactly the chosen seam. An empty seam can also be realized by an internal triangle if empty reports are forbidden. A common background with arbitrary minimum coverage can be added to both banks by repeating all unions of two different factors, since each edge belongs to its own factor and occurs in r−1 such unions. This preserves the invisible trade but makes it an actual positive-distance obstruction to deciding gluing from marginal information. In particular at r=7, single and pair marginals can agree on two four-report banks that do not glue; order three is exactly sufficient.

## Replay

Check 36 explicit paired trades through 12 ports, all 4,686 of their low-order projections, and the complement-character count at every tested depth.

```js
const wt=x=>{let t=0;while(x){x&=x-1;t++}return t};
let trades=0,projections=0,characters=0;
for(let r=2;r<=12;r++){
 const U=(1<<r)-1,H=Array.from({length:1<<r},(_,i)=>i).filter(i=>wt(i)%2===0), fold=x=>Math.min(x,U^x);
 for(let t=0;t<=Math.floor(r/2);t++){
  const seen=new Set();for(let x=0;x<=U;x++)if(wt(x)<=t)seen.add(fold(x));
  let want=0;for(let x=0;x<=U;x++)if(x<=U-x&&Math.min(wt(x),r-wt(x))<=t)want++;
  if(seen.size!==want||((seen.size===H.length)!==(t===Math.floor(r/2))))throw Error("rank");
  characters+=seen.size;
  if(t===Math.floor(r/2))continue;
  const S=Array.from({length:1<<(t+1)},(_,b)=>[Array.from({length:t+1},(_,i)=>(b>>i&1)?3<<(2*i):0).reduce((x,y)=>x|y,0),wt(b)%2?1:-1]);
  if(S.length!==2*(1<<t)||S.some(([s])=>wt(s)%2))throw Error("bad paired trade");
  for(let q=0;q<=U;q++)if(wt(q)<=t){
   const M=new Map();for(const [s,sign] of S){const k=s&q;M.set(k,(M.get(k)??0)+sign);}
   if([...M.values()].some(x=>x!==0))throw Error([r,t,q]);projections++;
  }
  const Q=Array.from({length:t+1},(_,i)=>1<<(2*i)).reduce((x,y)=>x|y,0);
  if(S.reduce((x,[s,sign])=>x+((s&Q)===Q?sign:0),0)===0)throw Error("too low degree");
  trades++;
 }
}
console.log({trades,projections,characters});
```
