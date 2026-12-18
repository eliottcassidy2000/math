# The optimal ten-cube deletion deck has unique completion

The [optimal eighty-center orbit](https://github.com/eliottcassidy2000/math/blob/2193413710014f91d2538ab2ea3ea871a89ebfc8/research/weil-split-witt-ten-cube-optimal-contact-orbit.md) has eight disjoint contacts and 64 isolated centers. On a fixed instance, independently keep both endpoints or delete either endpoint of each contact. This gives 3⁸=6561 partial boards on the sharp ten-cube center/mark line. **Every one uniquely determines its eighty-center completion.** In particular, exactly 18 ordinary optimal (10,72,3) code classes can be enlarged to an 80-center mixed board. This is an extension classification within the [562 published optimal 72-code classes](https://users.aalto.fi/~pat/72.html), not a classification of the remaining codes or of all intermediate-size mixed optima.

## Recover the original board

An allowed reinsertion into a valid mixed board may not lie at distance two from any surviving center; for it to make a contact it must have exactly one surviving neighbor at distance one. For the 256 full deletion choices (one endpoint removed per contact), I checked all 1024 potential word addresses. Exactly the eight deleted centers satisfy both conditions, for every choice. Any 80-center completion must add eight contact-bearing centers: there are eight new centers and eight final contacts, no contacts among the original 72, and the matching can use each new center only once. Thus it must add precisely the deleted words.

For a partial deletion of j endpoints, the retained board already has 8−j contacts. All j new centers again need exactly one contact with old centers: the count and the matching prohibit using two new centers for one contact. An exterior candidate satisfying the reinsertion test would still pass after deleting one endpoint on each remaining intact contact, preserving its unique neighbor. That would make it a candidate in a full deletion board, already excluded. Hence the same uniqueness holds for each partial choice without a separate physical-word search over all 6561 boards.

By uniqueness, an isometry between partial boards extends to an automorphism of their unique parent. The parent stabilizer has 32 parity-preserving and 32 parity-reversing elements, acting by permuting the eight contacts and, when needed, swapping their ends. The exact counts by number of deleted endpoints are
```
j                     0  1  2  3  4  5  6  7  8
isometry classes      1  1  8 18 51 66 76 40 18
```
The full-deletion count is exactly 18 ordinary-code classes since any optimal 72-code contained in any 80-center board leaves behind exactly one end of each contact. The earlier saturation orbit is unique, so all such completions occur in this deck. In labelled form there are exactly 58,060,800·256 = 14,863,564,800 extendable 72-word codes. That multiplication would overcount without unique restoration.

## Standalone replay

A stabilizer of the even shore is recovered from its weight-four pair counts and a full code-set test. The odd coset B is specified by the known explicit isometry. Parity reversers of the entire board are found by first applying the inverse of that isometry to send B to A, then a stabilizer of A; this is exhaustive. The ternary choices are 0=keep both, 1=delete the even endpoint, 2=delete the odd endpoint.

```js
const C=[0,63,85,90,99,142,147,184,201,228,267,278,293,332,377,413,418,455,464,510,519,537,554,621,624,673,694,706,732,763,819,828,833,863,870,900,922,943,1000,1013];
const pc=x=>{let t=0;for(;x;x&=x-1)t++;return t;};
const valid=new Uint8Array(1024);for(const x of C)valid[x]=1;
const code=(x,p)=>{let y=0;for(let i=0;i<10;i++)if(x>>i&1)y|=1<<p[i];return y;};
function pairs(t){const T=C.map(x=>x^t).filter(x=>pc(x)===4);return Array.from({length:10},(_,i)=>Array.from({length:10},(_,j)=>T.reduce((s,x)=>s+(x>>i&x>>j&1),0)));}
const M=pairs(0), sig=M.map(r=>r.slice().sort((a,b)=>a-b).join(","));
const group=[];
for(const t of C){
 const N=pairs(t),ns=N.map(r=>r.slice().sort((a,b)=>a-b).join(",")),p=[];
 function visit(k,mask){if(k===10){if(C.every(x=>valid[code(x,p)^t]))group.push([p.slice(),t]);return;}
 for(let j=0;j<10;j++)if(!(mask>>j&1)&&sig[k]===ns[j]&&p.every((x,i)=>M[k][i]===N[j][x])){
 p.push(j);visit(k+1,mask|(1<<j));p.pop();
 }}
 visit(0,0);
}
const kernel=C.filter(t=>C.every(x=>valid[x^t]));if(group.length!==320||kernel.length!==1)throw Error("Aut");

const P=[8,0,3,6,1,5,7,2,4,9], t0=847, B=C.map(x=>code(x,P)^t0);
const U=[...C,...B], K=[[99,107],[184,168],[293,309],[510,502],[537,529],[706,722],[863,847],[900,908]];
const key=x=>x.slice().sort((a,b)=>a-b).join(",");
for(let mask=0;mask<256;mask++){
 const gone=K.map(([a,b],i)=>mask>>i&1?a:b),D=U.filter(x=>!gone.includes(x)),can=[];
 for(let x=0;x<1024;x++){
  let hits=0,ok=true;
  for(const y of D){const d=pc(x^y);if(d===0||d===2){ok=false;break;}hits+=+(d===1);if(hits>1){ok=false;break;}}
  if(ok&&hits===1)can.push(x);
 }
 if(key(can)!==key(gone))throw Error("reinsertions "+mask);
}
const inv=Array.from({length:10},(_,i)=>P.indexOf(i));
const fix=group.filter(([p,t])=>key(B.map(x=>code(x,p)^t))===key(B)).map(([p,t])=>x=>code(x,p)^t);
const swap=group.map(([p,t])=>x=>code(code(x^t0,inv),p)^t).filter(f=>key(C.map(f))===key(B));
if(fix.length!==32||swap.length!==32)throw Error("board automorphisms");
const ix=new Map();K.forEach(([a,b],i)=>{ix.set(a,[i,1]);ix.set(b,[i,2]);});
const pw=Array.from({length:8},(_,i)=>3**i);
const perms=[...fix,...swap].map(f=>K.map(([a,b])=>[0,1,2].map(k=>{
 if(k===0)return 0;const [j,s]=ix.get(f(k===1?a:b));return pw[j]*s;
})));
const seen=new Set(),count=Array(9).fill(0);
for(let n=0;n<6561;n++)if(!seen.has(n)){
 const a=pw.map(w=>Math.floor(n/w)%3),j=a.filter(Boolean).length;
 for(const f of perms)seen.add(f.reduce((s,b,i)=>s+b[a[i]],0));
 count[j]++;
}
if(count.join(",")!=="1,1,8,18,51,66,76,40,18"||seen.size!==6561)throw Error("deletion orbit count");
console.log(count);
```

The [eight-cube one-contact parent result](https://github.com/eliottcassidy2000/math/blob/80fa4646ed767d2b41dc371aee6c567ccd18d982/research/split-witt-eight-cube-one-contact-unique-orbit.md) distinguishes old shores that have different restoring multiplicities; here the entire ten-cube deck has a single restoring board. The [doubling entropy argument](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d6e1f7ee55c706a88e933c89d16c3b89cc1a57a5/sources/littlewood-split-witt-doubling-contact-deletion-entropy.md) counts labelled deletion choices; the parent reconstruction here turns that count into exact orbit data. The [named-direction matching](https://github.com/eliottcassidy2000/math/blob/2193413710014f91d2538ab2ea3ea871a89ebfc8/research/weil-split-witt-ten-cube-optimal-contact-orbit.md) makes the ternary rank of the action physical rather than just a list of independent bits. This remains a finite packing and reconstruction result, not arithmetic gluing.
