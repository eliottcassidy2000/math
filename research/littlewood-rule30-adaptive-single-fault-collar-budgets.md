# Feedback saves two collar reads for one wrong bit at Rule 30 depth 10

Use the [full time-64 inherited fiber and genuine earlier physical left collars](https://github.com/eliottcassidy2000/math/blob/2db33f6c4ad3d57a28500db058c84e73402363a7/research/rule30-time64-full-fiber-fault-tolerant-collar-banks.md). A candidate came from the genuine row or one of the surviving compact inverse rivals. Each named earlier cell may be read once, with at most one wrong report. Allow the next cell to depend on previous answers. The exact worst-case read budgets are:

| backward depth | fixed | adaptive |
|---:|---:|---:|
| 9 | impossible | impossible |
| 10 | 9 | 7 |
| 11 | 7 | 6 |
| 12 | 6 | 5 |
| 13 and 14 | 3 | 3 |

At depth 9 a rival differs in only two physical cells. There is a complete observation vector one error from each candidate, so feedback cannot change the impossibility. At depths 13,14, common distinct cells give three reads; two never beat a single rival with one lie.

## Why the search is exact

Subtract the genuine bit from each read (XOR) so that truthful genuine answers are zeros. Along an all-zero transcript, keep two live sets of rivals, those agreeing with the transcript and those needing exactly one lie. If the first 1 is seen, a genuine candidate has already spent its lie. On that branch it can only emit zeros afterward; seeing a second 1 rejects immediately. The only decision needed there is a static multicover of the updated rival supports (hit twice for a zero-lie rival or once for a one-lie rival). The same multicover is a necessary condition on any all-zero suffix and gives a lower-bound prune. Two columns with the same current signature on living rivals are interchangeable *for the next choice*, but their remaining physical copies are kept. Exhausting all choices with one fewer read proves the lower bounds. The first result at depth 10 uses its first read at backward depth 10, left offset 6; it need not query cells in chronological order.

Below is the source enumeration followed by the adaptive recurrence. The final independent loop replays every upper policy against the genuine row, every surviving rival and each possible physical error location (including no error). This is a finite experiment with one adversarial error, not a statement about the stationary center or a comparison of hypothetical future Rule 30 histories.

```js
const {witnesses}=(()=>{
const N=64,K=16,I=65, n=131, genuine=[new Uint8Array(n)];genuine[0][I]=1;
function step(a){const b=new Uint8Array(n);for(let i=1;i<n-1;i++)b[i]=a[i-1]^(a[i]|a[i+1]);return b;}
for(let t=0;t<N;t++)genuine.push(step(genuine.at(-1)));
function back(x,r){const y=new Uint8Array(n);for(let j=I+r;j>=I-r;j--) {const v=x[j]^(y[j]|y[j+1]);if(j===I-r){if(v)return null;}else y[j-1]=v;}if(y[I-r])return null;return y;}
const C=Array(N+1).fill(0), witnesses=Array.from({length:N+1},()=>[]), allMatch=Array(N+1).fill(0);
for(let mask=0;mask<(1<<17);mask++){
 let x=genuine[N].slice(), marks=0n;for(let j=0;j<17;j++)if(mask>>j&1){x[I+32+j]^=1;x[I-32-j]^=1;}C[0]++;
 for(let k=1;k<=N;k++){x=back(x,N-k+1);if(!x)break;C[k]++;
  for(let j=0;j<K;j++){const i=I-N+k+j;if(x[i]!==genuine[N-k][i])marks|=1n<<BigInt((k-1)*K+j);}
  if(!marks)allMatch[k]++;
  if(mask&&k>=5)witnesses[k].push({mask,marks});
 }
}
return {C,witnesses,allMatch};
})();


function adaptive(rows,n,depth) {
 const pop=x=>{let n=0;while(x){x&=x-1n;n++}return n;};
 const pos=b=>b.toString(2).length-1;
 const raw=rows.map(x=>BigInt(x[1]));
 const cols=Array.from({length:n},(_,j)=>raw.reduce((m,r,i)=>r>>BigInt(j)&1n?m|1n<<BigInt(i):m,0n));
 const all=(1n<<BigInt(n))-1n, nr=raw.length, rall=(1n<<BigInt(nr))-1n;
 const bitlist=(a)=>{const r=[];for(let b;a;a^=b){b=a&-a;r.push(b);}return r};
 function feasible(v0,v1,avail,k){
  function f(v0,v1,avail,k){
   const live=[];let forced=0n;
   for(const b of bitlist(v0|v1)){
    const d=(v0&b)?2:1, U=raw[pos(b)]&avail, l=pop(U);
    if(l<d)return null;if(l===d)forced|=U;
    live.push([U,d,l,b]);
   }
   if(!live.length)return 0n;
   if(k<=0)return null;
   if(forced){
    const len=pop(forced);if(len>k)return null;
    let zero=0n,one=0n;
    for(const [A,d,l,b] of live){const c=d-pop(A&forced);if(c===2)zero|=b;else if(c===1)one|=b;}
    const z=f(zero,one,avail^forced,k-len);return z===null?null:z|forced;
   }
   live.sort((a,b)=>(a[2]-a[1])-(b[2]-b[1]));
   let pack=0n,need=0;
   for(const [A,d] of live)if(!(pack&A)){pack|=A;need+=d;if(need>k)return null;}
   const B=bitlist(live[0][0]).map(b=>[b,pop(cols[pos(b)]&(v0|v1))]).sort((a,b)=>b[1]-a[1]).map(z=>z[0]);
   for(const b of B){
    const S=cols[pos(b)];
    avail^=b;
    const z=f(v0&~S,(v1&~S)|(v0&S),avail,k-1);if(z!==null)return z|b;
   }
   return null;
  }
  return f(v0,v1,avail,k);
 }
 let calls=0;
 const memo=new Set();
 function go(v0,v1,U,k){
   if(!(v0|v1))return [];if(k<=0)return null;
   const key=[v0,v1,U,k].join();
   if(memo.has(key))return null;
   calls++;
   if(feasible(v0,v1,U,k)===null){memo.add(key);return null;}
   const seen=new Set();
   const order=bitlist(U).filter(b=>cols[pos(b)]&(v0|v1)).sort((a,b)=>pop(cols[pos(b)]&(v0|v1))-pop(cols[pos(a)]&(v0|v1)));
   for(const b of order){
    const j=pos(b),S=cols[j], label=String(S&(v0|v1)); if(seen.has(label))continue; seen.add(label);
    const UU=U^b;
    const yes=feasible(v0&S,(v1&S)|(v0&~S),UU,k-1);
    if(yes===null)continue;
    const no=go(v0&~S,(v1&~S)|(v0&S),UU,k-1);
    if(no!==null)return [[j,bitlist(yes).map(pos)],...no];
   }
   memo.add(key);return null;
 }
 const ans=go(rall,0n,all,depth);
 return {ans,calls};
}

const regimes=[[10,7],[11,6],[12,5],[13,3]];
for(const [d,k] of regimes){
 const rows=witnesses[d].map(z=>[z.mask,z.marks]);
 if(adaptive(rows,d*16,k-1).ans!==null)throw Error("lower bound");
 const ans=adaptive(rows,d*16,k).ans;if(!ans)throw Error("upper bound");
 for(const val of [0n,...rows.map(r=>r[1])])for(let err=-1;err<d*16;err++){
  let reads=0, out=true;
  const ask=j=>{reads++;return Number((val>>BigInt(j))&1n)^(j===err?1:0);};
  for(const [j,tail] of ans)if(ask(j)){
    out=!tail.some(ask);break;
  }
  if(out!==(val===0n)||reads>k)throw Error([d,val.toString(),err,reads]);
 }
}

```
