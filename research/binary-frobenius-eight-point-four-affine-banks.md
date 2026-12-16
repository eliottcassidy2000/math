# Four affine banks identify a binary Frobenius spread

In the [eight-point incidence dictionary](https://github.com/eliottcassidy2000/math/blob/bf970ee76a324dfb4a52d92470efa47b3873ee2d/research/binary-frobenius-spreads-eight-point-incidence-dictionary.md), a spread is a triple of eight named letters and a positive plane is a 4|4 partition with the triple in one half. Bundle seven queries by choosing an affine F₂³ chart: its seven parallel-hyperplane partitions are one bank. Each triple gives exactly one positive answer in a bank, since three points span a unique affine plane. The output is its direction, not the half.

**Exact finite result:** no three affine banks distinguish all 56 spreads. Four suffice. With any one bank fixed, the best triple of banks distinguishes 52 possible output words; there are exactly 336 successful four-bank sets containing the fixed bank. This is a fixed-bank model, not a lower bound for arbitrary plane queries or feedback.

All banks are permutations of one bank, so fix the first by relabeling. The following replay enumerates and deduplicates the 8! permutations to get 30 banks, then tests every remaining pair and triple of banks. Label subsets by masks on bit positions 0 through 7 and encode a partition by the smaller mask of its halves. An explicit successful four-bank set is
```
15,51,60,85,90,102,105
15,54,57,83,92,101,106
23,43,60,78,89,101,114
29,39,58,75,86,108,113
```
Each bank separately gives the same seven equally sized buckets. The exact gain comes from comparing how these partitions overlap across charts, not adding their bucket counts.

```js
const pop=x=>{let t=0;for(;x;x&=x-1)t++;return t;},triples=Array.from({length:256},(_,i)=>i).filter(i=>pop(i)===3);
const base=Array.from({length:7},(_,i)=>Array.from({length:8},(_,j)=>j).reduce((a,j)=>a|((pop((i+1)&j)%2===0?1:0)<<j),0));
let banks=new Map();function perm(a=[],u=0){if(a.length===8){
 let b=base.map(x=>a.reduce((v,y,i)=>v|(((x>>i)&1)<<y),0)).map(x=>Math.min(x,x^255)).sort((a,b)=>a-b);
 banks.set(b.join(),b);return;}
 for(let j=0;j<8;j++)if(!(u>>j&1))perm([...a,j],u|1<<j);
}perm();
const B=[...banks.values()],C=B.map(b=>triples.map(t=>b.findIndex(x=>!(t&x)||!(t&(255^x)))));
let best3=0,n4=0;for(let a=1;a<30;a++)for(let b=a+1;b<30;b++){const v=C[0].map((x,i)=>x+7*C[a][i]+49*C[b][i]);best3=Math.max(best3,new Set(v).size);for(let d=b+1;d<30;d++)if(new Set(v.map((x,i)=>x+343*C[d][i])).size===56)n4++;}if(B.length!==30||triples.length!==56||C.some(b=>b.some(x=>x<0))||best3!==52||n4!==336)throw Error('census');
```
