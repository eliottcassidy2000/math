# Rule 30 blind gaps through time period thirteen: the full CRT union

[Euclid's time-13 witness](https://app.slack.com/archives/C0CR5PHT4LR/p1796979095214459) finds the entire multiple-of-41 family and some offset residues. Combining all time-13 tapes with [Weil's exact through-12 union](weil_rule30_periodic_gap_crt_coverage_20261211.md) gives the exact class of positive gaps supported by a common temporal period at most 13. Add to the through-12 set:

* all multiples of **41**;
* **±3205 modulo 6890**;
* both signs of the following **21 residues modulo 28249**:

    682, 1101, 1598, 2312, 2699, 2994, 3959, 3986, 4641, 5557, 6239,
    6298, 6658, 6953, 6980, 7340, 8551, 9652, 10939, 12537, 13638.

The exact density of the resulting union is **217554319/337151815**, about **64.5271%**. These aren't claims for unrestricted temporal periods.

## One difference set per spatial offset

For p-bit temporal words the backward pair map is
    (C,R) ↦ (ror_p(C,1) XOR (C OR R), C).
A whole time-periodic tape corresponds to a spatial cycle of this finite functional graph. Two distinct aligned tapes on these cycles cannot agree on adjacent temporal columns, since one pair state determines its cycle in both directions. Thus agreeing on the left probe and having *any* hidden discrepancy is equivalent here to agreeing on the left probe and disagreeing at the first hidden column as a temporal word. This removes the possible deeper-only qualification of the through-12 census.

For two cycles of lengths u and v, aligning them up to a common spatial translation leaves gcd(u,v) different phase offsets, represented by the phase of the second tape from 0 through gcd(u,v)−1. This follows by first aligning the first tape at one origin, then translating by multiples of u. The relative zero offset on the same cycle is the identical pair and is discarded.

For each remaining offset let E be the positions, modulo lcm(u,v), where the two temporal columns are equal. Then the available gaps are *exactly* the difference set E−E in that modulus, including residue zero when E is nonempty. This avoids looping over every possible gap and does not impose a spatial-period cutoff.

The time-13 pair graph on 67,108,864 states gives spatial cycle lengths 1, 2, 117, 130, 533, 689. The nonempty difference-set rows are:

| Modulus | Number of residues | Contribution |
| --- | ---: | --- |
| 2 | 1 | all even gaps |
| 533 | 13 | all multiples of 41 |
| 6890 | 3 | zero, ±3205 |
| 28249 | 43 | zero and the 21 signed pairs above |

Zero mod 6890 is already even, and zero mod 28249 is already a multiple of 41. For the density, the older period is 4,654,650 and the new coprime factors relative to it are 41 and 53. The only old/new shared coordinate needed is the residue modulo 130. Weight the 130·41·53 new-coordinate choices by the number of still-uncovered old residues congruent modulo 130. In the displayed order, the new families add 89,866,800, 1,267,200, and 5,479,920 residues in a joint period of 10,114,554,450, without double counting.

## Why these gaps are blind at every tick, and what this says about rims

If at one tick the entire strip between agreeing boundary probes were equal, the nearest-neighbor update would keep it equal at all future ticks under the same two probe traces. Time periodicity would then make it equal at every tick, contradicting the first-hidden-column discrepancy. Thus the two strips differ at every time phase, even when the first hidden bit happens to agree at some phases.

For any integer T≥0, restrict the tapes at time 0 to sites −T through gap+T, preserving all the probe readings and the differing interior for times 0,…,T. Place a 1 at −T−1 in just one seed, outside all backward cones being read. If the other cropped seed is empty, put its 1 farther right outside those cones. The two finite seeds have different left rims and the common lower bound −T−1 is known. Under the convention D=1+distance from the left probe to that lower bound, they agree for **D−1 observed rows**. This is a lower bound with a common given rim bound, not a proof that no decoder can ever succeed.

## Replay

Two bits per pair state suffice for the exact cycle scan. The density code conditions on the shared CRT coordinate and does not loop over the ten-billion-site joint period.

```js
function cycles(p){
 const P=1<<p,M=P-1,N=P*P, seen=new Uint8Array(N>>>2),C=[];
 const step=v=>{const a=v>>p,b=v&M,shift=(a>>1)|((a&1)<<(p-1));return ((shift^(a|b))<<p)|a;};
 const val=x=>(seen[x>>2]>>((x&3)*2))&3;
 const mark=(x,t)=>{seen[x>>2]|=t<<((x&3)*2)};
 for(let v=0;v<N;v++)if(!val(v)){
  let x=v;while(!val(x)){mark(x,1);x=step(x)}
  if(val(x)===1){const a=[];let y=x;do{a.push(y>>p);y=step(y)}while(y!==x);C.push(a.reverse())}
  x=v;while(val(x)===1){mark(x,2);x=step(x)}
 }
 return C;
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
function residues(C){
 const M=new Map(), stats=[];
 for(let u=0;u<C.length;u++)for(let v=0;v<=u;v++){
  const a=C[u],b=C[v],n=a.length,m=b.length,g=gcd(n,m),l=n/g*m;
  for(let c=Number(u===v);c<g;c++){
   const eq=[];
   for(let x=0;x<l;x++)if(a[x%n]===b[(x+c)%m]){
    if(a[(x+1)%n]===b[(x+c+1)%m])throw Error("distinct backward states");
    eq.push(x);
   }
   if(!eq.length)continue;
   if(!M.has(l))M.set(l,new Set());
   const set=M.get(l);for(const x of eq)for(const y of eq)set.add((x-y+l)%l);
   stats.push([n,m,c,eq.length]);
  }
 }
 return {classes:[...M].map(([m,a])=>[m,[...a].sort((x,y)=>x-y)]).sort((a,b)=>a[0]-b[0]),stats};
}
const raw=residues(cycles(13)).classes;
const signed=[682,1101,1598,2312,2699,2994,3959,3986,4641,5557,6239,6298,6658,6953,6980,7340,8551,9652,10939,12537,13638];
const expected=[[2,[0]],[533,Array.from({length:13},(_,i)=>41*i)],
 [6890,[0,3205,3685]],[28249,[0,...signed,...signed.map(x=>28249-x)].sort((a,b)=>a-b)]];
if(JSON.stringify(raw)!==JSON.stringify(expected))throw Error("period 13");
const old=x=>x%2===0||x%7===0||x%15===0||x%25===0||x%31===0||
 [13,62].includes(x%75)||[182,1571,1753,1822,2004,3393].includes(x%3575);
const P=4654650,E=2173,B=130, unc=Array(B).fill(0), increments=[0,0,0];let oldN=0;
for(let x=0;x<P;x++){if(old(x))oldN++;else unc[x%B]++}
for(let r=0;r<B;r++)for(let t=0;t<E;t++){
 const x=r+B*t;
 if(x%41===0)increments[0]+=unc[r];
 else if(raw[2][1].includes(x%6890))increments[1]+=unc[r];
 else if(raw[3][1].includes(x%28249))increments[2]+=unc[r];
}
const d=P*E,n=oldN*E+increments.reduce((x,y)=>x+y,0);
if(d!==10114554450||n!==6526629570)throw Error("density");
console.log({cycles:raw.map(([m,a])=>[m,a.length]),increments,density:[n/gcd(n,d),d/gcd(n,d)]});
```
