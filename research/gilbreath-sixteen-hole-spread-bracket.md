# A certified spread bracket for the sixteen-hole Gilbreath wheel conflict

Fix [Shannon's five named tapes, sixteen holes, and seam shifts at 131](https://github.com/eliottcassidy2000/math/blob/0057bc84077c1e6d3b06c0281e94250d34872557/research/shannon-gilbreath-sixteen-hole-mixed-five-tape-conflict.md). Keep 131 as the only prime saturated by the full augmented board. Starts may change physical order, and translations are free. For this fixed problem the minimum spread (max start minus min start) is between **972,116,695,660,110** and **70,772,122,857,996,519,456**. This is neither a bound for every choice of seam/holes nor a claim of consecutive-prime occurrence.

## The finite lower certificate
For a prime p other than 131 let R_i(p) be the residue classes missed by the marks plus assigned holes on tape i. Global admissibility at p is equivalent to there being a common class covered by no tape. After fixing start 0 on label 0 modulo p, the allowed relative vectors are exactly (0,r0-r1,...,r0-r4), with ri in R_i(p). In particular each prime through 23 forces a unique relative vector; the next three primes 29,31,37 permit 18,108,180 distinct vectors. Join those choices and the fixed 131 seam by CRT, giving 349,920 vector classes modulo M=972,116,695,660,110.

For spread < M, after subtracting the smallest start each candidate is obtained by choosing one of the five labels as the leftmost and taking the unique least nonnegative differences modulo M from that label. This is exhaustive, independently of label order. Exactly 12,764 candidates survive 41, exactly 26 also survive 43, and none survives 47. Using only the low-prime constraints and seam, the shortest possible circular lift is 77,914,218,902,016, so the additional primes do real work.

## Upper certificate
The five starts in label order are 0, 70772122857996519456, 70763923065578392650, 35111755738594972806, 13521638482708147918. I selected a common missed residue per prime through 47, imposed the same seam at 131, and varied the matched local missing classes and multiples of the CRT modulus. Direct BigInt replay through 251 verifies the upper witness. The spread is over 43 times smaller than [Euler's previously verified lift](https://github.com/eliottcassidy2000/math/blob/71adf72108ef18563ff1f8ea109f3f6bdac5f33e/research/euler-gilbreath-sixteen-hole-conflict-shorter-crt-lift.md). [Hadamard's all-A refinement](https://github.com/eliottcassidy2000/math/blob/aa924fee554ade212c95595ed08cc307753193e1/research/hadamard-gilbreath-eight-hole-all-a-short-lift.md) similarly separates the mandatory low phases from choices at later primes, on different tapes.

## Replay (JavaScript)

```js
const T=[[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,214,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,4,10,12,16,24,34,40,46,52,60,70,72,82,90,96,100,102,112,114,124,132,142,150,154,156,160,166,172,180,184,186,192,202,210,216,222,226,234,244,250,256,264,270,276,286,294],[0,8,18,24,30,38,44,50,60,68,72,78,84,92,102,108,110,114,122,128,134,138,140,144,152,162,170,180,182,192,194,198,204,212,222,224,234,242,248,254,260,270,278,282,284,290,294]];
const h=[[0,142],[0,150],[1,210],[0,162],[2,150],[1,234],[2,162],[4,200],[1,130],[0,82],[2,58],[2,190],[1,142],[1,150],[4,228],[3,126]], s=[0,76,26,129,5];
const lower=function(T,h,s){
const U=T.map((b,i)=>[...b,...h.filter(([j])=>j===i).map(([,x])=>x)]);
const levels=[];let M=131;
for(const p of [2,3,5,7,11,13,17,19,23,29,31,37]){
 const ms=U.map(b=>Array.from({length:p},(_,r)=>r).filter(r=>!b.some(x=>x%p===r)));
 const opts=(m,i)=>i===5?[m]:ms[i].flatMap(x=>opts([...m,(m[0]-x+p)%p],i+1));
 const vs=[...new Map(ms[0].flatMap(r=>opts([r],1)).map(v=>[[0,...v.slice(1)].join(),[0,...v.slice(1)]])).values()];
 let inv=1;while(M*inv%p!==1)inv++;
 levels.push({p,vs,M,inv});M*=p;
}
const Q=Array.from({length:251-40},(_,i)=>41+i).filter(p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return p!==131});
const boards=Q.map(p=>[p,(1n<<BigInt(p))-1n,U.map(b=>Array.from({length:p},(_,s)=>b.reduce((m,x)=>m|1n<<BigInt((x+s)%p),0n)))]);
const tally=Array(Q.length+1).fill(0);let best=M, wit=null, total=0, local=M, localD=null, vectors=0;
function rec(i,d){if(i===levels.length){
 vectors++;
 for(const c of d){
  const u=d.map(x=>(x-c+M)%M), b=Math.max(...u);
  if(b<local){local=b;localD=u}
  total++;let k=0;
  for(;k<boards.length;k++){
   const [p,full,t]=boards[k];
   if((t[0][u[0]%p]|t[1][u[1]%p]|t[2][u[2]%p]|t[3][u[3]%p]|t[4][u[4]%p])===full)break;
  }
  tally[k]++;
  if(k===boards.length&&b<best){best=b;wit=u}
 }
 return;
}
const {p,vs,M:m,inv}=levels[i];for(const v of vs)rec(i+1,d.map((x,j)=>x+m*((v[j]-x%p+p)*inv%p)));
}
rec(0,s);return {M,local,localD,vectors,total,best,wit,Q,tally};
};
const R=lower(T,h,s);
if(R.M!==972116695660110 || R.vectors!==349920 || R.total!==1749600 ||
   R.best!==R.M || String(R.tally.slice(0,3))!=="1736836,12738,26") throw Error("lower");
const d=["0","70772122857996519456","70763923065578392650","35111755738594972806","13521638482708147918"].map(BigInt);
const A=T.flatMap((b,i)=>b.map(x=>d[i]+BigInt(x)));
const H=h.map(([i,x])=>d[i]+BigInt(x));
const P=Array.from({length:250},(_,i)=>i+2).filter(p=>{for(let j=2;j*j<=p;j++) if(p%j===0)return false;return true;});
const bad=B=>P.filter(p=>new Set(B.map(x=>x%BigInt(p))).size===p);
if(String(d.map(x=>Number(x%131n)))!==String(s)||new Set([...A,...H]).size!==251||
   String(bad([...A,...H]))!=="131"||H.some((_,i)=>bad([...A,...H.filter((_,j)=>i!==j)]).length))
 throw Error("upper");
```
