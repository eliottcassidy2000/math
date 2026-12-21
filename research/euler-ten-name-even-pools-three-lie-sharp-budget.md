# Three wrong answers on the ten-name slab

Extending the [two-lie calculation](gauss-ten-name-even-pool-adaptive-lies-and-erasures.md), the exact adaptive budgets are **13 for the coordinate name** and **14 for name and reversal**. With s announced erasures added, these are 13+s and 14+s for 0≤s≤16. Physical edges are never reread.

Every nonempty proper even pool is equivalent, up to complementing the answer, to a 2- or 4-name pool. Neither the empty nor the full pool comes from distinct opposition vertices in the physical-edge model. Name permutations preserve the legal pool set, so for the unsigned game the state is determined by the multiset of inconsistency levels of the ten names. In the signed game use the multiset of *ordered pairs* of levels: preserve which two hypotheses share a name and their sign order. Do not separately sort the two sign shores. This state quotient is exact; it does not discard the pairing.

The replay tests both successor states at each legal query. The sphere bound prunes but does not decide the game. For example, 20·(1+13+78+286)=7560 fits in 8192 transcripts, but depth 13 is impossible with unknown reversal. The quotient computes both lower and upper bounds below; on a feasible branch take the least-cost successful option in the actual labelled state.

```js
function solve(signed,D,L=3){
const n=10, N=signed?20:10, F=(1<<N)-1;
const pc=new Uint8Array(1<<N);for(let i=1;i<pc.length;i++)pc[i]=pc[i>>1]+(i&1);
const pools=[];for(let i=0;i<1024;i++)if(pc[i]===2||pc[i]===4)pools.push(signed?i|((1023^i)<<10):i);
const S=Array.from({length:D+1},(_,d)=>Array.from({length:L+1},(_,e)=>{let a=1,b=1;for(let j=1;j<=Math.min(e,d);j++){a=a*(d-j+1)/j;b+=a}return b}));
const w=(A,d)=>A.reduce((z,x,j)=>z+pc[x]*S[d][L-j],0);
function key(A,d){const h=Array(N).fill(L+1);A.forEach((a,j)=>{for(let i=0;i<N;i++)if(a>>i&1)h[i]=j});return d+":"+Array.from({length:n},(_,i)=>signed?h[i]*(L+2)+h[i+n]:h[i]).sort((a,b)=>a-b).join(",")}
const memo=new Map();
function win(A,d){
if(A.reduce((t,a)=>t+pc[a],0)<=1)return true;
if(!d||w(A,d)>2**d)return false;
const k=key(A,d);if(memo.has(k))return memo.get(k);
const opts=[], seen=new Set();
for(const p of pools){
const q=F^p,a=A.map((x,j)=>(x&p)|(j?A[j-1]&q:0)),b=A.map((x,j)=>(x&q)|(j?A[j-1]&p:0));
const x=w(a,d-1),y=w(b,d-1);if(Math.max(x,y)>2**(d-1))continue;
const z=[key(a,d-1),key(b,d-1)].sort().join("|");if(seen.has(z))continue;seen.add(z);
opts.push([Math.max(x,y),x>y?a:b,x>y?b:a]);
}
opts.sort((a,b)=>a[0]-b[0]);
for(const [_,a,b]of opts)if(win(a,d-1)&&win(b,d-1)){memo.set(k,true);return true}
memo.set(k,false);return false;
}
const result=win([F,...Array(L).fill(0)],D);return {signed,D,L,result,states:memo.size}
}
for(const [signed,q] of [[false,13],[true,14]]){
 const lo=solve(signed,q-1), hi=solve(signed,q);
 if(lo.result||!hi.result)throw Error("certificate failed");
}
```

Each 2-name or 4-name pool has respectively 35 or 30 physical copies, as in the two-lie note. Thus stock is immaterial through 30 attempts. To handle erasures, keep the binary-game state unchanged after each flagged erasure and spend a fresh physical copy on the selected pool; the lower bound follows by erasing the first s attempts before playing the binary game. These are observation budgets for the marked geometry, not Gilbreath gap reconstruction.
