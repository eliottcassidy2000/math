# Rule 30 pivot 41: 28 adaptive reads, with only two prepared final choices

For the same fixed seed and right-edge depth-41 pivot as the [29-read nonconsecutive bank](https://github.com/eliottcassidy2000/math/blob/93b7fef58ac4d6d447893c47a68b6c4dea07068e/research/rule30-pivot41-nonconsecutive-phase-banks-and-autocorrelation-obstruction.md), **27 fixed reads followed by at most one adaptive read recover time modulo 131072**. The last query is always either offset 1 or offset 6451. No single append to this particular 27-read prefix can recover all phases: a fixed append separates at most 11 of its 13 ambiguous pairs. This improves the measured clean adaptive upper bound, not the fixed upper bound or the fault-tolerant bounds.

## Exact replay

The half-period complement lets us recover an absolute phase from the relative-bit signature plus the anchor at offset 0. Work with representatives t below 65536 and group them by their read vector XOR its anchor value. When two representatives are in the same group, their actual phases giving a prescribed anchor may differ by the half-period shift. Consequently the separation at offset j for a representative pair t,u is exactly W(t+j) XOR W(u+j) XOR W(t) XOR W(u). The formula applies for either observed anchor value.

```js
const offsets=[0,48453,17403,50379,42585,14969,56410,112827,19209,111829,38155,283,13077,118237,583,117344,35504,31126,6298,59389,114523,76734,80721,39473,108232,34053,22281];
const L=1<<17,H=L/2,mask=L-1,W=new Uint8Array(L),cap=(1n<<42n)-1n;
let x=1n;
for(let t=0;t<L;t++){
 W[t]=Number(x>>41n&1n);
 x=(x^((x<<1n)|(x<<2n)))&cap;
}
if(x!==1n||!W.every((w,t)=>w!==W[(t+H)&mask]))throw Error('bad period');
const groups=new Map();
for(let t=0;t<H;t++){
 let key=0;
 for(const j of offsets.slice(1))key=2*key+(W[t]^W[(t+j)&mask]);
 if(!groups.has(key))groups.set(key,[]);
 groups.get(key).push(t);
}
const pairs=Array.from(groups.values()).filter(g=>g.length>1);
const bit=(t,u,j)=>W[(t+j)&mask]^W[(u+j)&mask]^W[t]^W[u];
if(pairs.length!==13||pairs.some(g=>g.length!==2))throw Error('bad fibers');
if(pairs.some(([t,u])=>!(bit(t,u,1)||bit(t,u,6451))))throw Error('bad split');
let max=0;
for(let j=0;j<H;j++)max=Math.max(max,pairs.filter(([t,u])=>bit(t,u,j)).length);
if(max!==11)throw Error('bad fixed-append bound');
```

Only 26 of the 65536 complementary classes need the last query, so the average is 27+13/32768 under uniform phase. This is the same structural distinction as a pair-XOR bank: the relative bit quotients out one global phase bit exactly; the query that splits an ambiguous pair can then depend on the named pair, rather than being paid as a fixed read for every phase. It does not concern the Rule 30 center trace.
