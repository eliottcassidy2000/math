# Five adaptive collar reads at depth 12 correct one wrong bit

Use [Hadamard's full inherited time-64 fiber](https://github.com/eliottcassidy2000/math/blob/f00985eb71309418f4b0d46b0d0517e063936235/research/hadamard-rule30-full-fiber-ancestor-depth-and-rim-budget.md) with compact inverse support trusted to depth 12. There are 29 competing rows. [The exact fixed one-error budget is six](https://github.com/eliottcassidy2000/math/blob/2db33f6c4ad3d57a28500db058c84e73402363a7/research/rule30-time64-full-fiber-fault-tolerant-collar-banks.md); [Shannon's adaptive erasure test](https://github.com/eliottcassidy2000/math/blob/e8fdbb2d92f98ce4173a28c221c241a46d82919e/research/shannon-rule30-time64-adaptive-one-erasure.md) needs three reads for one flagged erasure. With **one unflagged wrong answer**, exactly **five** adaptive physical reads are necessary and sufficient. This is a decision about genuine versus rival, not decoding which rival was supplied.

Normalize the genuine bit to zero at each position. Follow the left column on zero answers. On the first answer one, switch to the bank in the right column, reject on any further one, and otherwise accept at the end of that bank. If all answers on the left are zero, accept after its last read. There is no reread on any branch.

| Zero spine (inverse depth, left offset) | Remaining bank after one |
|---|---|
| (4,14) | (12,1), (6,12), (5,11) |
| (9,6) | (12,1), (9,10), (5,11) |
| (9,14) | (10,12), (8,14) |
| (12,1) | (12,4) |

## Why the recursion is exhaustive
Along the zero spine, for each rival count the queried cells at which it differs from the genuine row. Two mismatches eliminate it, one spends its lie, zero leaves its lie available. On an answer one at the next read, each live rival instead incurs one mismatch exactly if it *agrees* with the genuine value there. The genuine row has then spent its lie, so its only remaining admissible transcript is all zeros. Along that branch a bank must hit each rival's remaining support once if its lie is spent and twice otherwise. This multicover condition is both necessary and sufficient; feedback does not help once the surviving genuine transcript is unique. On the zero branch, use the same recursion on the remaining physical cells. A cell with no disagreements in the full fiber can be omitted for this lower bound: simulate an answer zero there, spending no lie and retaining all possibilities. Equal full signatures can be tried once at each state, by exchanging unread physical names, not by removing all repeated signature positions.

The exact search certifies no four-read tree. Its multicover subroutine chooses an unmet rival, branches on the first chosen position in that available disagreement support, and forces every position when available support equals remaining demand. On the all-zero spine the set of previously read cells is a sufficient state; branches on earlier unexpected bits have already been separately checked. The replay below also tests the displayed concrete policy against every single flip and the no-flip case on all 30 rows.

```js
const {C,witnesses,allMatch}=(()=>{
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

const solve=function(W,D,ms){
const rs=W.map(([_,s])=>BigInt(s)),ids=rs.reduce((a,b)=>a|b,0n);let nodes=0,cn=0;
const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n;},bits=x=>{let a=[];for(;x;x&=x-1n)a.push(x&-x);return a;},sig=b=>rs.reduce((m,r,i)=>m|((r&b)?1n<<BigInt(i):0n),0n);
const cmap=new Map(bits(ids).map(b=>[b,sig(b)]));
const cover=(R,available,k)=>{
 cn++;
 if(!R.length)return [];
 if(!k)return null;
 let forced=0n, live=[];
 for(const [r,n] of R){const p=r&available,q=pop(p);if(q<n)return null;if(q===n)forced|=p;live.push([p,n,q]);}
 if(forced){let m=pop(forced);if(m>k)return null;const z=cover(live.map(([r,n])=>[r,n-pop(r&forced)]).filter(x=>x[1]>0),available^forced,k-m);return z&&bits(forced).concat(z);}
 live.sort((a,b)=>(a[2]-a[1])-(b[2]-b[1]));let pack=0n,dem=0;
 for(const [r,n] of live)if(!(pack&r)){pack|=r;dem+=n;if(dem>k)return null;}
 const cand=bits(live[0][0]).map(b=>[b,live.reduce((s,[r])=>s+((r&b)!==0n),0)]).sort((a,b)=>b[1]-a[1]);
 let rem=available;
 for(const [b] of cand){rem^=b;const z=cover(live.map(([r,n])=>[r,n-Number(!!(r&b))]).filter(x=>x[1]>0),rem,k-1);if(z)return [b,...z];}
 return null;
};
function run(K){
const bad=new Set();
function go(S,k){
 nodes++;
 const R=rs.map(r=>[r,pop(r&S)]).filter(a=>a[1]<2);
 if(!R.length)return [];
 if(!k||bad.has(S))return null;
 const ava=ids^S;
 if(!cover(R.map(([r,n])=>[r,2-n]),ava,k)){bad.add(S);return null;}
 const seen=new Set();
 for(const b of bits(ava)){
  const v=cmap.get(b);if(seen.has(v))continue;seen.add(v);
  const RR=[];
  for(const [r,n] of R){const m=n+Number(!(r&b));if(m<2)RR.push([r,2-m]);}
  const suffix=cover(RR,ava^b,k-1);if(!suffix)continue;
  const z=go(S|b,k-1);if(z)return [[b,suffix],...z];
 }
 bad.add(S);return null;
}
return go(0n,K);
}
const pos=b=>b.toString(2).length-1, named=b=>[Math.floor(pos(b)/16)+1,pos(b)%16];
try{for(let k=3;k<=9;k++){const z=run(k);if(z)return {k,nodes,cover:cn,policy:z.map(([b,s])=>[named(b),s.map(named)])}}}catch(e){return {err:e.message,nodes,cover:cn}}
};
const W=witnesses[12].map(x=>[x.mask,x.marks]);
if(W.length!==29||solve(W,12,0).k!==5)throw Error("optimality");
const P=[[[4,14],[[12,1],[6,12],[5,11]]],[[9,6],[[12,1],[9,10],[5,11]]],[[9,14],[[10,12],[8,14]]],[[12,1],[[12,4]]]];
const bit=([d,i])=>1n<<BigInt((d-1)*16+i);
function decide(m,flip){
 let n=0;const ans=q=>Number(Boolean(m&bit(q)))^Number(n++===flip);
 for(const [i,S] of P)if(ans(i))return !S.some(ans);return true;
}
for(let f=-1;f<5;f++){
 if(!decide(0n,f)||W.some(([_,m])=>decide(m,f)))throw Error("policy");
}
```

This assumes one wrong collar answer and correct supporting data; it does not establish a statement about errors on the original Rule 30 row or the unbounded center.
