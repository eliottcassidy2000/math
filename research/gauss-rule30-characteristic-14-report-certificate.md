# Rule 30 moving trace: a one-step lookup and 14-report certificate

Extends [Shannon's 11-report bound](./rule30-repeated-characteristic-forbidden-language-entropy.md). The exact counts for 12, 13, and 14 reports are 1335, 2259, and 3813. The three extra levels give 72 more minimal forbidden words, for 102 in all and 450 proper-prefix states. An integer weighted-path certificate bounds the topological capacity by log₂(1.713064) < 0.777 bits per repeated characteristic report. Neither achievability nor a statement about the fixed-seed center column is claimed.

For an entrance x with 2L bits, the L-report word consists of the test x&3≠0 followed by the (L−1)-report word from the updated tail truncated to 2L−2 bits. The lookup therefore computes every entrance's word in one array access, after building the shorter table once: O(4^L) updates rather than O(L4^L). The last depth can stream straight into the support table. All forbidden factors occur at every position since the same rule applies to the tail there. As in Shannon's proof, keep longest viable suffix, and weight that finite graph by A^256 1. The exact replay checks 10^6 A u ≤ 1713064 u coordinatewise.

```js
let prev=new Uint16Array(1), prevS=new Uint8Array([1]), F=[], rows=[];
for (let L=1; L<=14; L++) {
  const M=4**L,N=2**L,mask=prev.length-1;
  const S=new Uint8Array(N),T=L<14?new Uint16Array(M):null;
  for(let x=0;x<M;x++){
    const w=((x&3)!==0?N/2:0)+prev[(x^((x>>>1)|(x>>>2)))&mask];
    if(T)T[x]=w;
    S[w]=1;
  }
  let before=F.length;
  for(let w=0;w<N;w++)
    if(!S[w]&&prevS[w>>1]&&prevS[w&(N/2-1)])
      F.push(w.toString(2).padStart(L,"0"));
  rows.push([S.reduce((a,b)=>a+b,0),F.length-before]);prev=T;prevS=S;
}
const P=[...new Set(F.flatMap(w=>Array.from({length:w.length},(_,i)=>w.slice(0,i))))];
const A=P.map(p=>[0,1].flatMap(b=>{
  const s=p+b;if(F.some(w=>s.endsWith(w)))return [];
  let i=0;for(let j=1;j<P.length;j++)if(P[j].length>P[i].length&&s.endsWith(P[j]))i=j;
  return [i];
}));
const apply=v=>A.map(e=>e.reduce((s,j)=>s+v[j],0n));
let v=P.map(()=>1n);for(let i=0;i<256;i++)v=apply(v);
if(JSON.stringify(rows.slice(-3))!==JSON.stringify([[1335,13],[2259,19],[3813,40]])
 ||F.length!==102||P.length!==450
 ||apply(v).some((w,i)=>v[i]===0n||1000000n*w>1713064n*v[i]))throw Error("certificate");
```

Three archive lenses: cycle-space read banks separate named reports from information rank; finite-phase clock sampling says which time order has actually been tested; aggregate acceptance vs alternation warns that counting viable words doesn't recover their individual continuation sets. The certificate keeps the latter in its suffix state rather than interpolating from three counts.