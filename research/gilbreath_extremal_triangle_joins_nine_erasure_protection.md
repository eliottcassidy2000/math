# Ten shared offset erasures are needed to hide an overlap of the four extremal triangles

**Result.** In the four [38-gap extremal templates](https://github.com/eliottcassidy2000/abstract-structures/commit/588c350ec8fb23a2f61542841e0f653653b19f21), any positive-width gap overlap violates prime admissibility even after *nine* arbitrary offset observations have been erased. Ten is sharp. Prime 19 alone protects all eleven possible joins against **one** erasure; mod 23 alone, which suffices with full visibility, does not. These are statements about the fixed templates, not all Gilbreath cones or actual prime-gap distributions.

This splices the [gap-disjointness join check](https://github.com/eliottcassidy2000/abstract-structures/commit/c6b42c246733cae4083a4d662e12aae7da6ad54c) with the [shared-slot fiber formula](https://github.com/eliottcassidy2000/math/commit/3afd1bcb2b56e3efe93dddde6ff4a0df40b57c74). The archive's [rooted chord-necklace census](https://github.com/eliottcassidy2000/math/commit/d93519e3cb85a1e33b1e1a21a609d476567283ce) is used only as a reminder to preserve ordered/marked endpoint data; the computed joins are not cyclic orbits.

## Certificate

Index templates in the order below from zero, and join a suffix of template i to the matching prefix of j, with shift h. The optimum erasure counts over all prime tests are:

| i | j | h | Erasures |
|---|---|---|---|
| 0 | 1 | 37 | 25 |
| 0 | 2 | 37 | 29 |
| 0 | 3 | 37 | 29 |
| 1 | 1 | 37 | 25 |
| 1 | 2 | 37 | 29 |
| 1 | 3 | 37 | 30 |
| 2 | 0 | 35 | 10 |
| 2 | 0 | 37 | 18 |
| 3 | 1 | 37 | 26 |
| 3 | 2 | 37 | 25 |
| 3 | 3 | 37 | 25 |

The unique minimum is the three-gap join (2,0,35). An explicit optimal set of **zero-based offset slots** is {36,40,44,48,50,52,60,62,69,70}. For this join the full list of exhausted primes is 11,13,17,19,23,29,31,37,43. Prime 19 has no singleton fiber in any join. For the full nine-erasure protection, five primes suffice, and fewer cannot: the minimum-cardinality banks are exactly {7,11,13,19} plus any one of {17,23,31}. The primes not exhausted in the eleven joins cannot affect the test.

## Proof and replay

Once a raw word is fixed, erasing offsets cannot create an exhausted prime. For each exhausted prime, one entire residue fiber must disappear. So the exact cost is the minimum cardinality of a union obtained by choosing one fiber per exhausted prime. The same union can remove fibers at several different primes, so adding their separate minimum costs would not be valid. For each of the eleven suffix-prefix joins the replay enumerates all the fibers, then searches these unions with a monotone cardinality bound. There are at most 76 offsets, so primes beyond the tested range cannot exhaust. Checking at most five primes in the useful universe is enough for minimum cardinality, since five already suffice.

```js
const words=["01013212232221202108701231012322212312","21013212232221202108701231012322212312","21321222321013210780120212223221231010","21321222321013210780120212223221231012"];
const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73];
const J=[];
for(let i=0;i<4;i++)for(let j=0;j<4;j++)for(let h=1;h<38;h++){
  if(words[i].slice(h)!==words[j].slice(0,38-h))continue;
  const w=words[i]+words[j].slice(38-h),s=[0];
  for(const g of w)s.push(s.at(-1)+2*(Number(g)+1));
  if(s.length>76)throw Error("width");
  const f=P.map(p=>{
    const b=Array(p).fill(0n);s.forEach((x,k)=>b[x%p]|=1n<<BigInt(k));
    return b.every(Boolean)?b:[];
  });
  J.push({i,j,h,s,f});
}
const pc=x=>{let n=0;while(x){x&=x-1n;n++;}return n;};
function cost(j,bank,limit=Infinity){
  const choices=bank.map(k=>j.f[k]).filter(f=>f.length).sort((a,b)=>a.length-b.length);
  let best=limit;
  function go(i,mask,n){
    if(n>=best)return;
    if(i===choices.length){best=n;return;}
    for(const x of choices[i])go(i+1,mask|x,pc(mask|x));
  }
  go(0,0n,0);return best;
}
const I=P.map((p,i)=>i).filter(i=>J.some(j=>j.f[i].length));
const got=J.map(j=>cost(j,I));
if(String(got)!=="25,29,29,25,29,30,10,18,26,25,25")throw Error(got);
if(Math.min(...J.map(j=>cost(j,[P.indexOf(19)])))!==2)throw Error("19");
if(Math.min(...J.map(j=>cost(j,[P.indexOf(23)])))!==1)throw Error("23");
const j=J[6],marks=[36,40,44,48,50,52,60,62,69,70];
const mask=marks.reduce((s,i)=>s|(1n<<BigInt(i)),0n);
if(j.h!==35||!j.f.filter(f=>f.length).every(f=>f.some(x=>(x&mask)===x)))throw Error("witness");
const winners=[];
for(let t=1;t<(1<<I.length);t++){
  const b=I.filter((_,i)=>t>>i&1);
  if(b.length<=5&&J.every(j=>cost(j,b,10)===10))winners.push(b.map(i=>P[i]).join(","));
}
if(String(winners.sort())!==String(["7,11,13,17,19","7,11,13,19,23","7,11,13,19,31"].sort()))throw Error(winners);
```

The arithmetic does not require any global quota on the number of hot gaps in the ambient tape. It does require one common observation mask on the joined interval. The claim concerns gap overlap, not boundary contact or covers by non-extremal triangles. For the actual-prime obstruction problem, see the distinct hypotheses in [Chase–Hunter–Tao's deterministic criterion](https://arxiv.org/html/2607.08712v1#S1.SS4).
