# The sharp unwanted-site budget on the trigram wheels through 31

The [minimum-span templates](https://github.com/eliottcassidy2000/math/blob/ae3c32f6f833097cc12b172858e8cfc5af6f2102/research/ramanujan-gilbreath-width-ten-trigram-sharp-span-and-separation.md) are
`A_b=(1,2,4,6,b,2,4,b,2,1)` and `B_b=(1,2,4,b,2,4,6,b,2,1)`. Offsets are twice prefix sums. This extends the [composite-coverage scan through 19](https://github.com/eliottcassidy2000/math/blob/2343823455acc2d8007e709561212ef9d2393b3d/research/gilbreath-trigram-wheel-complement-pareto.md).

| Wheel model | Unwanted even offsets in the objective | Max forced composite by primes through 31 | Number of maximizing phase vectors |
|---|---:|---:|---:|
| A18, independent span 116 | 48 | 44 | 2 |
| B18, independent span 116 | 48 | 44 | 11 |
| A33/B33, same unshifted phase, span 176 | 80 distinct offsets across the two tapes | 66 | 16 |
| A18 then B18 at separation 180 | 96 | 83 | 2 |
| B18 then A18 at separation 450 | 96 | 78 | 53 |

For the aligned A33/B33 objective, each tape individually has 78 unwanted offsets. The union has 80 distinct offsets, four of which are *required by the other tape*: **26, 80, 84, 96**. A common unshifted phase cannot force any of these composite, even if we add arbitrarily many guard primes and still require that the same phase avoid both sets of required sites. This is not a barrier to independently guarding disjoint windows: their starts can agree on the small wheel while differing at the added primes.

## Optimizing the separation, not just the wheel

If the two span-116 windows may be separated arbitrarily, the sharp best is to cover 88 of the 96 extras (leave eight). Neither projection can cover more than 44, so the bound is absolute for this wheel. The **least disjoint separation**, either order, attaining both individual optima is **446,032,470**, with B18 first. The optimal vectors in prime order 3,5,7,11,13,17,19,23,29,31 are
```
B18: 2,2,4,2,8,12,12,11,26,1
A18: 2,2,6,6,8,14,15,13,26,7
```
Uncovered offsets relative to their respective starts are B: 36,60,72,84 and A: 12,30,72,84. CRT on the phase differences, including even separation, gives the least positive lift for each of the 2×11 possible maximizing pairs in each order. The common CRT modulus is 200560490130. The minimum separation 180 leaves 13, so saving five extra guards costs a much longer gap between starts in this exact wheel model.

At a fixed separation, if one uses only *new primes larger than the whole combined span* to finish guarding, their minimal number is exactly the number of uncovered offsets: each such prime can cover at most one of them, and assigning distinct primes works by CRT without hitting a required site. Thus the two certified plans require respectively 13 or 8 such large guards. These are constructive presieves and resource counts, not actual prime windows; they do not claim Dickson's conjecture or Gilbreath's global conjecture.

## Replay

For each prime p, an allowed base residue avoids the eleven required offsets of each window (or their shifted union). Its covered unwanted offsets form a bitset. The choices at different primes are independent by CRT, and their union is exactly the set certified composite for sufficiently large positive starts. Hence exhausting all choices proves the maxima, not just the displayed witnesses.

```js
const A=b=>[1,2,4,6,b,2,4,b,2,1], B=b=>[1,2,4,b,2,4,6,b,2,1];
const off=w=>w.reduce((l,x)=>[...l,l.at(-1)+2*x],[0]);
const P=[3,5,7,11,13,17,19,23,29,31];
const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
function wheel(reqs, spans){
 const req=[...new Set(reqs.flat())];
 const U=[...new Set(spans.flatMap(([lo,hi],i)=>
   Array.from({length:(hi-lo)/2-1},(_,j)=>lo+2*j+2).filter(x=>!reqs[i].includes(x))))];
 const C=P.map(p=>Array.from({length:p},(_,r)=>r)
     .filter(r=>!req.some(x=>(x+r)%p===0))
     .map(r=>[r,U.reduce((z,x,i)=>(x+r)%p===0?z|(1n<<BigInt(i)):z,0n)]));
 const r=[];let best=-1,rows=[],total=0;
 function search(i,mask){
   if(i===P.length){
      total++;
      let n=pop(mask);
      if(n<best)return;
      if(n>best){best=n;rows=[];}
      rows.push([r.slice(),U.filter((x,i)=>!(mask&(1n<<BigInt(i))))]);
      return;
   }
   for(const [s,M] of C[i]){r.push(s);search(i+1,mask|M);r.pop();}
 }
 search(0,0n);return [best,U.length,rows,total];
}
const a=off(A(18)), b=off(B(18));
const cases=[
 wheel([a],[[0,116]]),wheel([b],[[0,116]]),
 wheel([off(A(33)),off(B(33))],[[0,176],[0,176]]),
 wheel([a,b.map(x=>x+180)],[[0,116],[180,296]]),
 wheel([b,a.map(x=>x+450)],[[0,116],[450,566]])
];
const counts=cases.map(([n,v,r,t])=>[n,v,r.length,t]);
if(JSON.stringify(counts)!==JSON.stringify([
  [44,48,2,9192960],[44,48,11,6019200],[66,80,16,2413152],
  [83,96,2,50400],[78,96,53,22932]
]))throw Error(JSON.stringify(counts));
const add=(r,j,H)=>{
 let t=0n,M=2n;
 for(let i=0;i<P.length;i++){
   const p=BigInt(P[i]), q=BigInt((j[i]-r[i]+P[i])%P[i]);
   while(t%p!==q)t+=M;
   M*=p;
 }
 return t>H?t:t+M;
};
let least=null;
for(const [r] of cases[0][2])for(const [s] of cases[1][2])
 for(const d of [add(r,s,116n),add(s,r,116n)])if(least===null||d<least)least=d;
if(least!==446032470n)throw Error(String(least));
```

Archive parallels: the [first-hit address audit](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fold-right-edge-preimages-and-addressed-bit-audits.md) separates finding all required sites from excluding extras; [Pell reflection constraints](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pell-short-reflection-relations-and-disjoint-dyadic-banks.md) motivate CRT on the same start, not optimizing two independently selected starts; [first-drop versus first-join frontiers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/first-drop-first-join-ferrers-frontiers.md) motivate trading an address budget against a witness budget.
