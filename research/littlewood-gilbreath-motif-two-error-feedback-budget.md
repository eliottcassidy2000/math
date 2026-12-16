# Two wrong reports on the 64 Gilbreath wheel motifs

Use the same 64 normalized conflict motifs and numerical report |S mod p| at distinct primes p>5 as in the [universal fixed-bank census](https://github.com/eliottcassidy2000/math/blob/17b8e2bbd54e183e8fc63c62327c4c093b072c01/research/fermat-gilbreath-sixty-four-motif-prime-read-budget.md), with |S| announced without error. Extending the [count-specific one-error calculation](https://github.com/eliottcassidy2000/math/blob/f23f411edcdc2566bde25afbe0523eaf2a05ddec/research/fermat-gilbreath-sixty-four-motif-prime-read-budget.md#choosing-a-bank-after-the-trusted-count-is-announced) to two errors gives:

| Wrong reports allowed | Universal fixed list | Fixed list chosen from the count | Fully adaptive queries | Least prime cap at either count-specific optimum |
|---:|---:|---:|---:|---:|
| 0 | 3 | 2 | 2 | 23 |
| 1 | 6 | 5 | 5 | 37 |
| 2 | 11 | **9** | **8** | **71** |

At two errors, the 19-mark class (nine motifs) forces the eight-query adaptive depth and the nine-query count-specific fixed budget. For that class a winning depth-eight strategy under cap 71 can start at prime 13. The cap 71 lower bound is independent of that strategy: a pair in the 19-mark class differs only at 13, 23, 31, 37 and 71, so without 71 the adversary can keep the pair indistinguishable even with unlimited feedback. Primes above 206 report only the trusted count.

## Exact decision test

For the adaptive search retain disjoint masks S_j of the candidates contradicting exactly j reports so far, for 0≤j≤e, and the unused-prime bank. A numeric reply whose truthful class is B sends S_j to `(S_j & B) | (S_(j−1) & ~B)`, with S_−1 empty. Test every resulting class plus one outside-alphabet reply. If at most one candidate survives, succeed. If two candidates have joint unused error budget at least the number of distinguishing available reads (capped by remaining depth), they can stay indistinguishable along an adversarial continuation. A query common to all live candidates is unnecessary because its truthful branch leaves the candidate state unchanged but uses up a query.

The fixed search instead demands minimum Hamming distance 2e+1 within the class. It covers each pair that many times, with one incidence per distinct prime. Both recurrences enumerate finite decisions, not random tests. This is a codebook result about named motif reports, not prime-train existence or a mapping to tournament tilings.

## Replay

```js
const E=[[0,3,8,18,29,32,53],[0,6,14,27,41,47,71]],D=[[60,63],[72,75]],ph=[0,3],P=[];
for(let q=2;q<=220;q++)if(P.every(p=>q%p))P.push(q);
const mod=(a,p)=>(a%p+p)%p;
const clash=([a,h],[b,k])=>k-h<D[a][b];
const shape=X=>[...new Set(X.flatMap(([a,h])=>E[a].map(i=>i+h)))].sort((a,b)=>a-b);
const adm=S=>P.filter(p=>p>5&&p<=S.length).every(q=>new Set(S.map(x=>x%q)).size<q);
function extend(R){
 let T=[];for(const [X,S] of R){
   const hmax=Math.max(...X.map(([a,h])=>h+Math.max(...D[a])));
   for(let a=0;a<2;a++)for(let h=X.at(-1)[1]+1;h<hmax;h++)
    if(!mod(h-ph[a]+ph[X[0][0]],15)&&X.some(z=>clash(z,[a,h]))){
     const Y=[...X,[a,h]],U=shape(Y);if(adm(U))T.push([Y,U]);
    }
 }return T;
}
let R=[[[[0,0]],E[0]],[[[1,0]],E[1]]],C=[R];while(R.length&&C.length<12){R=extend(R);C.push(R);}

const X=C.slice(0,5).flat(),w=Math.max(...X.map(([,S])=>S.at(-1)));
const J=P.filter(p=>p>5&&p<=w),A=X.map(([,S])=>[S.length,...J.map(p=>new Set(S.map(h=>h%p)).size)]);

const groups=new Map();for(let i=0;i<A.length;i++){const m=A[i][0];if(!groups.has(m))groups.set(m,[]);groups.get(m).push(i);}

function policy(IDs,cap,e,depth){
 const n=IDs.length,Q=J.map((p,j)=>({p,j:j+1})).filter(q=>q.p<=cap&&new Set(IDs.map(i=>A[i][q.j])).size>1);
 const All=(1n<<BigInt(Q.length))-1n, T=(1<<n)-1, memo=new Map(), between=Array.from({length:n},()=>Array(n).fill(0n));
 for(let i=0;i<n;i++)for(let j=0;j<i;j++)for(let k=0;k<Q.length;k++)if(A[IDs[i]][Q[k].j]!==A[IDs[j]][Q[k].j])between[i][j]|=1n<<BigInt(k);
 const pc=x=>{let z=0;for(;x;x&=x-1n)z++;return z};
 const R=Q.map(q=>[...new Set(IDs.map(i=>A[i][q.j]))].map(a=>IDs.reduce((u,i,j)=>u|(A[i][q.j]===a?1<<j:0),0)));
 function win(S,L,k){
  const alive=S.reduce((a,b)=>a|b,0);
  if((alive&(alive-1))===0)return -2;
  if(!k)return -1;
  const key=S.join(',')+';'+L+';'+k;if(memo.has(key))return memo.get(key);
  const errs=Array(n).fill(-1);
  for(let i=0;i<n;i++)for(let j=0;j<=e;j++)if(S[j]&(1<<i))errs[i]=e-j;
  for(let i=0;i<n;i++)if(errs[i]>=0)for(let j=0;j<i;j++)if(errs[j]>=0&&Math.min(k,pc(L&between[i][j]))<=errs[i]+errs[j]){memo.set(key,-1);return -1;}
  const cand=[];
  for(let i=0;i<Q.length;i++)if(L&(1n<<BigInt(i))){
   const b=R[i].filter(z=>z&alive);if(b.length<=1)continue;b.push(0);
   const states=b.map(z=>S.map((s,h)=>(s&z)|(h?(S[h-1]&~z):0)));
   states.sort((s,t)=>pc(BigInt(t.reduce((a,b)=>a|b,0)))-pc(BigInt(s.reduce((a,b)=>a|b,0))));
   cand.push([i,states,states.reduce((a,t)=>Math.max(a,pc(BigInt(t.reduce((a,b)=>a|b,0)))),0)]);
  }
  cand.sort((a,b)=>a[2]-b[2]);
  for(const [i,states] of cand)if(states.every(s=>win(s,L^(1n<<BigInt(i)),k-1)!==-1)){memo.set(key,i);return i;}
  memo.set(key,-1);return -1;
 }
 const i=win([T,...Array(e).fill(0)],All,depth);return {ok:i!==-1,root:i<0?null:Q[i].p,nodes:memo.size};
}
function fixed(I,t,cap,d){
 const pairs=[];for(let i=0;i<I.length;i++)for(let j=0;j<i;j++)pairs.push([I[i],I[j]]);
 if(!pairs.length)return true;
 const Q=J.map((p,j)=>[p,pairs.reduce((s,[u,v],i)=>s|(A[u][j+1]!==A[v][j+1]?1n<<BigInt(i):0n),0n)]).filter(([p,b])=>p<=cap&&b);
 const pc=x=>{let n=0;for(;x;x&=x-1n)n++;return n;},F=(1n<<BigInt(pairs.length))-1n,M=new Set();
 const hits=pairs.map((_,i)=>Q.reduce((a,[,q],j)=>a|(q>>BigInt(i)&1n?1n<<BigInt(j):0n),0n));
 function go(B,used,rem){
  if(B[d-1]===F)return true;if(!rem||M.has(used))return false;M.add(used);
  let best=null,low=Infinity;
  const debts=B.map(b=>F&~b);
  for(let i=0;i<pairs.length;i++){
   const k=BigInt(i),n=debts.reduce((z,b)=>z+Number(b>>k&1n),0);if(!n)continue;
   const h=hits[i]&~used,z=pc(h);if(z<n||rem<n)return false;
   if(z/n<low){best=h;low=z/n;}
  }
  const need=debts.reduce((a,b)=>a+pc(b),0);
  const g=Q.map(([,b],i)=>[i,pc(b&debts[d-1])]).filter(([i])=>!(used>>BigInt(i)&1n)).sort((a,b)=>b[1]-a[1]);
  if(g.slice(0,rem).reduce((a,[,g])=>a+g,0)<need)return false;
  for(const [i] of g)if(best>>BigInt(i)&1n){const b=Q[i][1];if(go(B.map((m,j)=>m|(j?B[j-1]&b:b)),used|1n<<BigInt(i),rem-1))return true;}
  return false;
 }
 return go(Array(d).fill(0n),0n,t);
}
if(X.length!==64||w!==206||groups.get(19).length!==9)throw Error('codebook');
for(const [e,feedback,tailored,cap] of [[0,2,2,23],[1,5,5,37],[2,8,9,71]]){
 const I=[...groups.values()],d=2*e+1;
 if(!I.every(g=>policy(g,cap,e,feedback).ok&&fixed(g,tailored,cap,d)))throw Error('upper');
 if(I.every(g=>policy(g,206,e,feedback-1).ok)||I.every(g=>fixed(g,tailored-1,206,d)))throw Error('depth lower');
 if(I.every(g=>policy(g,cap-1,e,feedback).ok)||I.every(g=>fixed(g,tailored,cap-1,d)))throw Error('prime cap lower');
}
const g=groups.get(19);
if(policy(g,206,2,7).ok||fixed(g,8,206,5)||policy(g,70,2,8).ok)throw Error('19 lower');

```

## Which prime can go first?

Under the sharp depth-eight, cap-71 budget, **exactly 13 of the 17 primes p>5 up to 71 can be first** in the nine-motif, 19-mark class:
```
13, 17, 19, 23, 29, 31, 37, 41, 43, 53, 59, 61, 71
```
The four failures are **7, 11, 47, 67**. All four are nonconstant reports on this class; their failure is not a loss of information on the first move alone. Test each fixed first query against all first replies, then run the same solver at depth seven. Another [independent exact replay](https://github.com/eliottcassidy2000/math/blob/52be209aaea4d8b1d2ec9b0ac34293d0fb01b95a/research/heraclitus_gilbreath_sixty_four_motif_mixed_fault_feedback_20261216.md) confirms the budgets and also permits marked erasures.

```js
function firstPrimes(IDs,cap,e,depth){
 const n=IDs.length,Q=J.map((p,j)=>({p,j:j+1})).filter(q=>q.p<=cap&&new Set(IDs.map(i=>A[i][q.j])).size>1);
 const All=(1n<<BigInt(Q.length))-1n, T=(1<<n)-1, memo=new Map(), between=Array.from({length:n},()=>Array(n).fill(0n));
 for(let i=0;i<n;i++)for(let j=0;j<i;j++)for(let k=0;k<Q.length;k++)if(A[IDs[i]][Q[k].j]!==A[IDs[j]][Q[k].j])between[i][j]|=1n<<BigInt(k);
 const pc=x=>{let z=0;for(;x;x&=x-1n)z++;return z};
 const R=Q.map(q=>[...new Set(IDs.map(i=>A[i][q.j]))].map(a=>IDs.reduce((u,i,j)=>u|(A[i][q.j]===a?1<<j:0),0)));
 function win(S,L,k){
  const alive=S.reduce((a,b)=>a|b,0);
  if((alive&(alive-1))===0)return -2;
  if(!k)return -1;
  const key=S.join(',')+';'+L+';'+k;if(memo.has(key))return memo.get(key);
  const errs=Array(n).fill(-1);
  for(let i=0;i<n;i++)for(let j=0;j<=e;j++)if(S[j]&(1<<i))errs[i]=e-j;
  for(let i=0;i<n;i++)if(errs[i]>=0)for(let j=0;j<i;j++)if(errs[j]>=0&&Math.min(k,pc(L&between[i][j]))<=errs[i]+errs[j]){memo.set(key,-1);return -1;}
  const cand=[];
  for(let i=0;i<Q.length;i++)if(L&(1n<<BigInt(i))){
   const b=R[i].filter(z=>z&alive);if(b.length<=1)continue;b.push(0);
   const states=b.map(z=>S.map((s,h)=>(s&z)|(h?(S[h-1]&~z):0)));
   states.sort((s,t)=>pc(BigInt(t.reduce((a,b)=>a|b,0)))-pc(BigInt(s.reduce((a,b)=>a|b,0))));
   cand.push([i,states,states.reduce((a,t)=>Math.max(a,pc(BigInt(t.reduce((a,b)=>a|b,0)))),0)]);
  }
  cand.sort((a,b)=>a[2]-b[2]);
  for(const [i,states] of cand)if(states.every(s=>win(s,L^(1n<<BigInt(i)),k-1)!==-1)){memo.set(key,i);return i;}
  memo.set(key,-1);return -1;
 }
 const S=[T,...Array(e).fill(0)],ans=[];
 for(let i=0;i<Q.length;i++){
  const b=R[i].concat(0),states=b.map(z=>S.map((s,h)=>(s&z)|(h?(S[h-1]&~z):0)));
  states.sort((s,t)=>pc(BigInt(t.reduce((a,b)=>a|b,0)))-pc(BigInt(s.reduce((a,b)=>a|b,0))));
  if(states.every(s=>win(s,All^(1n<<BigInt(i)),depth-1)!==-1))ans.push(Q[i].p);
 }
 return ans;
}
if(firstPrimes(groups.get(19),71,2,8).join()!=="13,17,19,23,29,31,37,41,43,53,59,61,71")throw Error("first-prime census");
```
