# A five-return survivor contains no four-return survivor

The [global depth-one through depth-three census](https://github.com/eliottcassidy2000/math/blob/13e0fe85a352c9b949aa7d82cd4e281a6651bc6b/research/gilbreath-hub-global-joint-prime-banks-depth123.md) and [four-through-seven census](https://github.com/eliottcassidy2000/math/blob/6bf2c2b5ad56f43a309b6c68ba287f2819db7cea/research/gilbreath-hub-depth-four-seven-joint-prime-banks.md) choose the individually permissive prime bank separately at each depth. Their accepted languages are not related by simple truncation. At five returns this failure is total: **none of the 164,224 survivors has either four-return window in the four-return survivor set.** The certified vocabulary and physical advance are the same throughout.

Let W_m be the ordered m-tuples accepted by the full individually m-permissive bank, and use the original mixed-radix word IDs 0,…,107. This counts the two possible (m−1)-windows of every W_m member:

| m | neither passes | suffix only | prefix only | both | distinct prefixes | distinct suffixes |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 14,420 | 24 | 0 | 0 | 252 | 972 |
| 4 | 78,778 | 4,728 | 0 | 0 | 5,526 | 21,888 |
| 5 | 164,224 | 0 | 0 | 0 | 19,680 | 20,432 |

For example (14,9,26,84,4) survives at depth five, but neither (14,9,26,84) nor (9,26,84,4) survives its respective depth-four test. The obstruction is to assembling deeper admissibility by gluing words already accepted at shallower depths.

## Why truncation is valid only for a fixed tested bank

For any one prime, if (w₀,…,wₘ₋₁) survives from phase r, its prefix survives from r and its suffix from r+60060. This continues to hold across any fixed finite set of primes. However, when comparing W_m with W_(m−1), primes individually permitting m−1 but not m returns are added back. They can reject the shorter window. Conversely any prime individually permitting a longer word individually permits its shorter windows, so dropping the extra lower-depth primes is exactly the information lost. Large primes beyond 180m+1 cannot veto any m-word because its endpoints number at most that much. Thus all census statements use finite complete banks and have no prime-existence hypothesis.

## Exact prefix replay

Generate offsets for the 108 words in the [ordered five-block replay](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md), including the deterministic blocks. The array O lists deduplicated endpoint offsets in the mixed-radix order. A position's bitset retains only those original starting phases that work at that position; intersection therefore preserves one phase throughout the complete word. Prefilter using the 12 shortest summed phase boxes, but require all remaining primes at each leaf. This is an exact search, not a test of a random subset or of a single phase.

```js
function language(m) {
 const primes=[];
 for(let p=2;p<=180*m+1;p++)if(primes.every(q=>p%q))primes.push(p);
 const banks=[];
 for(let p of primes.filter(p=>p>13)){
  const legal=Array.from({length:p},()=>[]);
  for(let i=0;i<O.length;i++){
   const bad=new Uint8Array(p);
   for(const o of O[i])bad[(p-o%p)%p]=1;
   for(let r=0;r<p;r++)if(!bad[r])legal[r].push(i);
  }
  const boxes=legal.map((_,r)=>Array.from({length:m},(_,j)=>legal[(r+60060*j)%p]))
                   .filter(v=>v.every(q=>q.length));
  if(!boxes.length)continue;   
  const B=Array.from({length:m},()=>Array(O.length).fill(0n));
  boxes.forEach((box,i)=>box.forEach((slot,j)=>slot.forEach(w=>B[j][w]|=1n<<BigInt(i))));
  const all=(1n<<BigInt(boxes.length))-1n;
  if(B.every(v=>v.every(x=>x===all)))continue;
  const bill=boxes.reduce((n,b)=>n+b.reduce((a,s)=>a*s.length,1),0);
  banks.push({p,B,all,bill});
 }
 banks.sort((a,b)=>a.bill-b.bill||a.p-b.p);
 const fast=banks.slice(0,12),tail=banks.slice(12),out=[],W=[];
 function dfs(i,live){
  if(i===m){
   for(const {B,all} of tail){let z=all;for(let j=0;j<m&&z;j++)z&=B[j][W[j]];if(!z)return;}
   out.push(W.slice());return;
  }
  for(let w=0;w<O.length;w++){
   const N=[];let q=0;
   for(;q<fast.length;q++){const z=live[q]&fast[q].B[i][w];if(!z)break;N.push(z);}
   if(q!==fast.length)continue;
   W[i]=w;dfs(i+1,N);
  }
 }
 dfs(0,fast.map(q=>q.all));
 return out;
}
let old=new Set(language(2).map(w=>w.join()));
const expect=[[14420,24,0,0,252,972],[78778,4728,0,0,5526,21888],[164224,0,0,0,19680,20432]];
for(let m=3;m<=5;m++){
 const words=language(m), bins=[0,0,0,0],P=new Set(),S=new Set();
 for(const w of words){
  const a=w.slice(0,-1).join(),b=w.slice(1).join();
  P.add(a);S.add(b);bins[2*Number(old.has(a))+Number(old.has(b))]++;
 }
 if(JSON.stringify([...bins,P.size,S.size])!==JSON.stringify(expect[m-3]))throw Error(m);
 old=new Set(words.map(w=>w.join()));
}
```

Compare [the cap-291 full-wheel cutoff](https://github.com/eliottcassidy2000/math/blob/59e317a5bae411f2f49af5b41d593b83f1f688b5/research/gilbreath-cap291-no-88-gap-prime-plateau-through-1e20.md): these complete repeats are deliberately tested only against primes selected at the indicated depth. No consecutive-prime realization or leading-wall implication follows.

## The two-prime audit for the failed four-return windows

Use [the exact four-return ten-prime bank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-hub-depth-four-unique-ten-prime-bank.md) in order 137,149,151,157,167,173,179,191,223,229. Encode its failed primes by bits 0,…,9. On the 164,224 five-return survivors the exact failed-mask census is
```
prefix: (12,3072) (20,3456) (24,7488) (28,77248)
        (44,1984) (52,5248) (56,2880) (60,62848)
suffix: (4,7712) (8,9408) (12,37856)
        (20,15648) (24,12736) (28,80864)
```
Entries are (bitmask, number of five-tuples). **The same two primes 151 and 157 reject every four-window**, whether it is the prefix or the suffix. Either prime alone fails to reject some suffix; among this ten-prime bank their pair is the unique minimum suffix audit. For the prefix, any two of 151,157,167 work, and no singleton in the displayed bank works. The counts can be replayed by using the same legal-position masks at depth four for the ten listed primes, and taking the bitwise intersection along each of the two length-four windows of each accepted five-tuple. This audit concerns failures of a shorter window restored to the *shallower* bank, not incompatibility of 151 and 157 when the two primes are asked about five returns.
