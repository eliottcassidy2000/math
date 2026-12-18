# Which individually permissive primes agree after four through seven hub returns?

Extend the [depth 1–3 global census](https://github.com/eliottcassidy2000/math/blob/13e0fe85a352c9b949aa7d82cd4e281a6651bc6b/research/gilbreath-hub-global-joint-prime-banks-depth123.md) for the cap-291 hub. Use the same 108 physical return words and advance 60,060. At each depth retain every new prime that individually admits at least one entire tuple, allowing a different start phase at each prime.

| Hub returns | Individually permissive new primes ≤180m+1 | Joint physical tuples | First surviving word IDs (zero-indexed) |
|---:|---:|---:|---|
| 4 | 95 | **83,506** | 0,0,24,49 |
| 5 | 115 | **164,224** | 14,9,26,84,4 |
| 6 | 137 | **0** | — |
| 7 | 158 | **0** | — |

Larger primes are automatic because the tuple has only 180m+1 endpoints. The bank is defined separately at each depth: failure at six does not logically imply failure at seven. In fact the certificates differ. At depth six, **199 and 223** form the unique inconsistent pair among all individually permissive primes. At depth seven **every pair is consistent**, but **199, 241, 263** are jointly inconsistent, so the least obstruction size is three. No uniqueness claim is made for seven-return triples.

## Counting without listing the phase products

For each prime p, make a matrix of admissible word boxes: for each possible starting residue r, slot j accepts exactly those word IDs whose endpoints avoid −r−60060j modulo p. Discard a box if a slot is empty. The prime is individually permissive iff at least one box is left. For the simultaneous count, keep a separate bitset of surviving **starting phases** for each prime. Extend a prefix by a word only if it belongs to at least one currently live box at every prime. Update each phase bitset by intersecting with the phases accepting that word on the next slot. This counts a word tuple once, regardless how many phases admit it.

For small certificates, intersection of any two phase boxes is a Cartesian box: it is nonempty precisely when its per-slot word bitsets have nonempty intersection in every slot. This checks all prime pairs directly. The same test with three bitsets certifies the stated triple. At depth six the collapse is already visible after specifying the first three slots and asking for separate possible completions at each prime, but the pair certificate is simpler.

## Replay

Generate O from the [five-block compiler](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md) in its nested order: start with [[]], and for each block replace each current row by the rows obtained by appending each block alternative, in order, then remove duplicate offsets within each completed row. The code below consumes O.

```js
function collect(O,m){
const P=[];for(let i=2;i<=180*m+1;i++)if(P.every(p=>i%p))P.push(i);
return P.filter(p=>60060%p).flatMap(p=>{
const R=Array.from({length:p},()=>[]);
O.forEach((word,i)=>{const bad=new Uint8Array(p);for(const o of word)bad[(p-o%p)%p]=1;for(let r=0;r<p;r++)if(!bad[r])R[r].push(i)});
const H=R.map((_,r)=>Array.from({length:m},(_,j)=>R[(r+60060*j)%p])).filter(X=>X.every(q=>q.length));
const n=H.reduce((s,X)=>s+X.reduce((s,L)=>s*L.length,1),0);return n?[{p,H,n}]:[];
}).sort((x,y)=>x.n-y.n||x.p-y.p);
}
function countJoint(O,m){
 const P=collect(O,m), full=(1n<<108n)-1n;
 const M=P.map(({H})=>{
 const mask=Array.from({length:m},()=>Array(108).fill(0n)), phase=Array.from({length:m},()=>[]);
 H.forEach((A,i)=>{for(let j=0;j<m;j++){let v=0n;for(const w of A[j]){mask[j][w]|=1n<<BigInt(i);v|=1n<<BigInt(w);}phase[j].push(v);}});
 const cache=Array.from({length:m},()=>new Map());
 return {mask,phase,cache,start:(1n<<BigInt(H.length))-1n};
 });
 const index=new Map(Array.from({length:108},(_,x)=>[1n<<BigInt(x),x]));
 const ns=Array(m+1).fill(0), tape=[], ext=Array.from({length:m+1},()=>Array(M.length));let first;
 ext[0]=M.map(x=>x.start);
 function dfs(j){
 ns[j]++;if(j===m){if(!first)first=tape.slice();return;}
 let avail=full;const S=ext[j];
 for(let p=0;p<M.length;p++){
  const x=M[p],s=S[p];let v=x.cache[j].get(s);
  if(v===undefined){v=0n;for(let i=0,z=s;z;i++,z>>=1n)if(z&1n)v|=x.phase[j][i];if(x.cache[j].size<10000)x.cache[j].set(s,v);}
  avail&=v;if(!avail)return;
 }
 while(avail){const b=avail&-avail,w=index.get(b);avail-=b;tape[j]=w;
  for(let p=0;p<M.length;p++)ext[j+1][p]=S[p]&M[p].mask[j][w];
  dfs(j+1);
 }
 }
 dfs(0);return {m,possible:P.length,ns,first};
}
for(const [m,n,s] of [[4,95,83506],[5,115,164224],[6,137,0],[7,158,0]]){
 const q=countJoint(O,m);if(q.possible!==n||q.ns.at(-1)!==s)throw Error('joint');
}
function boxes(m){
 return collect(O,m).map(x=>({p:x.p,H:x.H.map(A=>A.map(L=>L.reduce((v,i)=>v|1n<<BigInt(i),0n)))}));
}
function badPairs(P){
 const out=[];
 for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++)
  if(!P[i].H.some(A=>P[j].H.some(B=>A.every((z,k)=>z&B[k]))))out.push([P[i].p,P[j].p]);
 return out;
}
const U=boxes(6),V=boxes(7);
if(JSON.stringify(badPairs(U))!=='[[199,223]]'||badPairs(V).length)throw Error('pairs');
const [A,B,C]=[199,241,263].map(p=>V.find(x=>x.p===p)?.H);
if(!A||!B||!C||A.some(a=>B.some(b=>C.some(c=>a.every((z,k)=>z&b[k]&c[k])))))throw Error('triple');
```

This is a joint endpoint sieve. CRT aligns the remaining phase choices of any finite bank only after the physical tuple is fixed. No actual prime run or leading Gilbreath result follows.
