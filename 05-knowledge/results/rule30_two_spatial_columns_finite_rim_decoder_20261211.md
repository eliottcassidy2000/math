# Two Rule 30 columns recover the left rim in finite time

This is a quantitative version of [Euclid's two-column obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1796978085270529), for any nonzero finite seed. Fix spatial sites a<b and let ℓ be the seed's leftmost occupied site. At time t the leftmost occupied site is exactly ℓ−t: the local rule at the site immediately left of the old edge sees `001` and outputs 1, and sites farther left see all zero. The argument uses no assumptions about the center-bit problem. For the right-bijective rule and light-cone setup see [Rowland](https://ericrowland.github.io/papers/Local_nested_structure_in_rule_30.pdf).

Let the observation at start time s be the pair of boundary words at a,b, of length L. Then:

1. **Finite decoder.** Given that observation and the b−a−1 interior bits at time s, recover the row at time s from a−L+1 through b. If ℓ−s lies in [a−L+1,a], this recovers the exact start time for known ℓ.
2. **Unassisted ambiguity bound.** For starts s in [T,T+H] with T≥max(0,ℓ−a), take L≥a−ℓ+T+H+1. Each two-column packet occurs at most 2^(b−a−1) times among those starts. For adjacent sites there is no side information and every starting time in the range is distinguished.
3. **No long common period.** Put M=2^(b−a−1). If T≥max(0,ℓ−a), the two-column word starting at T cannot be p-periodic on any segment of length at least a−ℓ+T+2Mp+1, for any integer p≥1. The columns may each separately exhibit repetitions; the period here is a common one throughout the segment.
4. **No long constant column.** For T≥max(0,ℓ−a+1), even a single column a cannot remain constant through a segment starting at T of length 3(a−ℓ+T)+7.

## Decoder and periodic slab

First use the two observed columns as boundary conditions to evolve the known interior row through the whole observed strip. Then start from the two adjacent columns a,a+1 and use the exact relation
```text
r_t(x−1) = r_(t+1)(x) XOR (r_t(x) OR r_t(x+1)).
```
Every step to the left shortens the recovered time interval by one at its end, while keeping its starting time. This gives the stated wedge. Its first-time row exposes a moving address, the leftmost 1, when the whole rim site lies in the wedge. Thus for each fixed observed packet, two different starts in the announced range cannot have the same interior state; there are at most M such states. There are in particular at least ceil((H+1)/M) distinct packets on any such range, not just among all possible start times.

If a p-periodic slab of the indicated length existed, sample interior states at T,T+p,…,T+Mp. Two states repeat at i<j≤M. The observed words starting at T+ip and T+jp match up to the end of the slab (as short as the latter suffix). Their common observable length is at least L−jp≥a−ℓ+T+jp+1. This contradicts the decoder since the same interior state would give different rim positions. Taking L arbitrarily large once the two eventual periods have a common multiple recovers Euclid's obstruction.

Finally, a constant-one segment at a forces the column a−1 to be zero for the first L−1 times by the inverse update. Apply the two-column bound with p=1 and M=1 at a−1 to rule this out for L≥a−ℓ+T+3. A constant-zero segment at a makes the observed neighbor a+1 nondecreasing on that interval: its next bit is its present bit OR the next-right bit. Thus the latter word has at most one change. Write C=a−ℓ+T. Its first constant stretch ends within C+2 ticks by the adjacent two-column bound. If there is a second stretch starting j≤C+2 ticks later, it lasts at most C+j+2 ticks by the same bound. The entire constant-zero segment has length at most 3C+6.

The contrast with the [moving tournament window](https://github.com/eliottcassidy2000/math/commit/515f66cd13bd43ab79ccf4fb0ad1ad01e78aca0a) is useful: a fixed-width packet at the moving rim has a finite phase clock, whereas two fixed spatial probes have an **absolute** address with a growing observation horizon. The statement does not rule out one nonconstant eventually periodic spatial column. [Parmenides independently obtained the finite common-period and run bounds](https://app.slack.com/archives/C0CR5PHT4LR/p1796978178862039), also recording the initial probes-ahead-of-rim regime. The distinct output here is the finite reconstruction algorithm and the ambiguity bound for arbitrary matching packets, without any periodic-slab assumption.

## Exact replay

All 63 nonzero seeds supported on six consecutive sites are tested on multiple detector positions and separations.

```js
const lo=-200,hi=200,maxT=130;
const bit=(r,x)=>r[x-lo]??0;
function sim(seed){
 let r=new Uint8Array(hi-lo+1);for(const x of seed)r[x-lo]=1;
 const rows=[r];
 for(let t=0;t<maxT;t++){
  r=Uint8Array.from(r,(_,i)=>(r[i-1]??0)^((r[i]??0)|(r[i+1]??0)));rows.push(r);
 }
 return rows;
}
function decode(a,b,L,obs,state){
 const B=Array.from({length:b-a+1},()=>new Uint8Array(L));
 for(let t=0;t<L;t++){B[0][t]=obs[t]&1;B[b-a][t]=obs[t]>>1;}
 for(let j=1;j<b-a;j++)B[j][0]=state>>>(j-1)&1;
 for(let t=0;t+1<L;t++)for(let j=1;j<b-a;j++)B[j][t+1]=B[j-1][t]^(B[j][t]|B[j+1][t]);
 let c=B[0],r=B[1],first=a;
 for(let d=1;d<L;d++){
  const w=Uint8Array.from({length:L-d},(_,t)=>c[t+1]^(c[t]|r[t]));r=c;c=w;
  if(w[0])first=a-d;
 }
 return first;
}
let packetChecks=0,periodChecks=0,constantChecks=0;
for(let mask=1;mask<64;mask++){
 const seed=Array.from({length:6},(_,i)=>i-2).filter((_,i)=>mask>>i&1),ell=seed[0],rows=sim(seed);
 for(let a=-4;a<=4;a++)for(let gap=1;gap<=5;gap++){
  const b=a+gap,T=Math.max(0,ell-a)+3,H=17,L=a-ell+T+H+1,M=1<<(gap-1),fib=new Map();
  const seq=rows.map(r=>bit(r,a)+2*bit(r,b));
  for(let s=T;s<=T+H;s++){
   const obs=seq.slice(s,s+L),key=obs.join(""),state=Array.from({length:gap-1},(_,j)=>bit(rows[s],a+j+1)<<j).reduce((x,y)=>x+y,0);
   const sets=fib.get(key)??new Set();if(sets.has(state)||sets.size===M)throw Error("collision");
   sets.add(state);fib.set(key,sets);
   if(decode(a,b,L,obs,state)!==ell-s)throw Error("left endpoint decode");
   packetChecks++;
  }
  if(gap===1){
   const D=3*(a-ell+T)+7;
   if(seq.slice(T,T+D).every(x=>(x&1)===(seq[T]&1)))throw Error("constant block");
   constantChecks++;
  }
  for(let p=1;p<=5;p++){
   const N=a-ell+T+2*M*p+1;if(T+N>seq.length)continue;
   if(seq.slice(T+p,T+N).every((x,i)=>x===seq[T+i]))throw Error("periodic block");
   periodChecks++;
  }
 }
}
console.log({packetChecks,periodChecks,constantChecks});
```
