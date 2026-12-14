# Fault and polynomial tradeoffs at the depth-45 trusted window

These are exact optima in the 58-label cap-14 shape model, on the fixed trusted Rule 90 window of ten cells at depth 45, offset 1. A single protected checksum bit is retained in every row.

| Raw fault interface | Minimum taps | An optimal tap list |
|---|---:|---|
| One named erasure, XOR chosen for the surviving taps | 4 | 31,32,132,133 |
| One blind erasure with individual fixed default fills | 4 | 34,35,132,138 (fill first tap with 1; others 0) |
| One blind uniform zero-fill erasure | 5 | 30,35,129,135,143 |
| One blind compacted deletion | 5 | 30,35,129,135,143 |
| One unflagged flipped bit | 6 | 30,32,36,136,138,140 |
| One unflagged wrong gap register | 7 | 32,35,36,126,132,135,140 |
| One compacted deletion and one flip together | 12 | 26,28,30,35,36,40,81,132,137,138,140,141 |

Separation of one missing coordinate requires at least two taps in each of the first two disjoint pair difference supports. Thus the only four-tap candidates are the 4,356 selections of two from each twelve-bit support. The first two witnesses attain this bound. No four-tap bank works for zero-fill or compaction; the same five-tap bank handles either interface. The polarized four-tap solutions consist of exactly two tap sets with eight (tap set, fill mask) solutions total. Each interface explicitly includes no fault; neither side gets the erased coordinate in the blind rows. The last three tap minima are from [the chart and signed-graph proof](https://github.com/eliottcassidy2000/math/blob/8520ccfd19c3f852b03d8b84a28dfb4078cc22bc/research/gilbreath_cap14_blind_bit_and_register_corruption_20261214.md) and [the compound-channel proof](https://github.com/eliottcassidy2000/math/blob/21ce4f53c487282b6cfa5f35c193c245db7e1206/research/gilbreath_cap14_compound_blind_deletion_flip_exact_twelve_20261214.md).

## Joint degree at twelve taps

Pad a compacted eleven-bit word at the end with zero. Allow a Boolean indicator saying whether the word had eleven or twelve bits, but do not give the checksum the missing address. A solution is a single polynomial in these thirteen Boolean inputs. Every one of the 340 successful ordered twelve-tap representative profiles requires degree at least four. Of them, **199** have exact degree four and **141** exact degree five. These are profile counts, not labeled tap-set counts. In particular optimal degree is **four among tap-optimal banks**. The compound witness in the table also admits a quartic dropping the length indicator altogether, provided the shorter word is padded as stated. The alternative witness in the original compound note needs degree five even with the indicator. This is about finite shape recovery, not about actual prime-2 wall behavior.

To derive the monomial equations, join each received word to its pristine endpoint by a same-output condition. Join the different endpoints within each trusted doubleton by an opposite-output condition. All of these are linear equations in the squarefree monomial coefficients. The earlier signed-graph check supplies exactly the profiles for which at least one unrestricted function exists; elimination only prices the degree within that set. Two independent local conditions are not a substitute for the joint polynomial.

The archive's [monomial frame normalizer](https://github.com/eliottcassidy2000/abstract-structures/commit/a4e654a8a76cf4d9141b17ab4683ec0deeb44c61) distinguishes what an ordered chart retains from what a simultaneous frame can recover; the [simplex incidence operator](https://github.com/eliottcassidy2000/abstract-structures/commit/7fd927395e7aa97f9e89ff73d1a2f73a0c72eac0) suggests using monomial coordinates rather than enumerating truth tables; [local cut syndromes](https://github.com/eliottcassidy2000/abstract-structures/commit/58befdeb22960f64021260b6433942d9c6989c76) suggest separating correctability from the resource used to realize it.

## Replay addendum
Use the variables `Y, A, choose, mixed` of the [compound replay](https://github.com/eliottcassidy2000/math/blob/21ce4f53c487282b6cfa5f35c193c245db7e1206/research/gilbreath_cap14_compound_blind_deletion_flip_exact_twelve_20261214.md). Add:

```js
function assigns(X,T,fill){
 const L=T.length,W=X.map(row=>T.reduce((m,p,j)=>m|(row[p]<<j),0));const adj=Array.from({length:1<<L},()=>[]);
 function add(a,b){adj[a].push(b);adj[b].push(a);}
 for(let i=0;i<W.length;i+=2){
  const V=k=>[W[k],...T.map((_,j)=>(W[k]&~(1<<j))|(fill&(1<<j)))];
  for(const a of V(i))for(const b of V(i+1))add(a,b);
 }
 let color=[];for(let j=0;j<adj.length;j++)if(adj[j].length&&color[j]===undefined){color[j]=0;let q=[j];for(const a of q)for(const b of adj[a]){if(color[b]===undefined){color[b]=color[a]^1;q.push(b);}else if(color[b]===color[a])return false;}}return true;
}
const D=[0,1].map(i=>Y[2*i].flatMap((v,p)=>v===Y[2*i+1][p]?[]:[p]));
let polarized=0, patterns=0, four=0;
for(const a of choose(D[0],2))for(const b of choose(D[1],2)){
 const t=[...a,...b].sort((a,b)=>a-b); four++;
 A(!assigns(Y,t,0)&&!mixed(Y,t,0,1));
 let ok=0;for(let w=0;w<16;w++)ok+=Number(assigns(Y,t,w));
 polarized+=Number(ok>0);patterns+=ok;
}
A(four===4356&&polarized===2&&patterns===8);
A(assigns(Y,[34,35,132,138],1));
const clean=[30,35,129,135,143];
A(assigns(Y,clean,0)&&mixed(Y,clean,0,1));
const xt=[31,32,132,133];
for(const e of xt)A(Array.from({length:16},(_,s)=>s).some(s=>
 !(s>>(xt.indexOf(e))&1)&&Array.from({length:7},(_,i)=>i).every(i=>
 xt.reduce((b,p,j)=>b^((s>>j&1)&(Y[2*i][p]^Y[2*i+1][p])),0)===1)));

function poly(X,T,d,flag=true){
 const w=T.length, mark=flag?1<<w:0, n=w+Number(flag);
 const pop=x=>{let t=0;while(x){x&=x-1;t++}return t};
 const M=Array.from({length:1<<n},(_,i)=>i).filter(x=>pop(x)<=d);
 const J=M.map((_,i)=>1n<<BigInt(i));
 const Y=X.map(row=>T.reduce((a,p,i)=>a|(row[p]<<i),0)), vals=new Map;
 function val(x){let v=vals.get(x);if(v!==undefined)return v;v=0n;for(let k=0;k<M.length;k++)if((x&M[k])===M[k])v|=J[k];vals.set(x,v);return v;}
 const B=new Map;
 function add(a,b){while(a){const p=a&-a, r=B.get(p);if(r){a^=r[0];b^=r[1]}else{B.set(p,[a,b]);return true}}return b===0;}
 for(let i=0;i<Y.length;i++){
  const a=Y[i],v=val(a);
  if(!add(v^val(Y[i^1]),1))return null;
  for(let m=-1;m<w;m++){
   const lost=m!==-1, z=lost?((a&((1<<m)-1))|((a>>(m+1))<<m)|mark):a;
   for(let p=-1;p<w-Number(lost);p++){
    const b=p<0?z:z^(1<<p);
    if(!add(v^val(b),0))return null;
   }
  }
 }
 let c=0n;
 for(let k=M.length-1;k>=0;k--){
  const pair=B.get(J[k]);if(!pair)continue;
  let t=pair[0]&c, b=pair[1];while(t){t&=t-1n;b^=1;}if(b)c|=J[k];
 }
 return M.filter((_,i)=>(c&J[i])!==0n);
}

const Q=[0,0,0,0,0,0];
const sparseWitness=[26,28,30,35,36,40,81,132,137,138,140,141];
A(poly(Y,sparseWitness,4,false));
for(let i=5;i<=7;i++)for(let j=5;j<=12-i;j++)for(const z of outs[12-i-j])for(const p of l[i])for(const q of h[j]){
 const T=[...p,...q,...z].sort((a,b)=>a-b);if(!mixed(Y,T))continue;
 A(!poly(Y,T,3));
 const d=poly(Y,T,4)?4:5; A(d===4||poly(Y,T,5));Q[d]++;
}
A(Q[4]===199&&Q[5]===141);
```
