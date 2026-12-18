# Width 52: exact noisy read budgets at the earliest conditioned deadlines

Use the [full-guard product-conditioned width-52 fibers](https://github.com/eliottcassidy2000/math/blob/a8b3b3d6249b060aebc312915e49a942804c9083/research/ramanujan-gilbreath-width52-product-conditioned-apex-deadline.md): the two products, end parity bits and old apex parity are supplied before reading. Future answers are only the parities of successive apices, with common known appended parity. An append may be skipped, but past appends cannot be queried and no phase can be reread. The catalog has 462 nontrivial relative fiber types, the largest of size 11.

The earlier replay gives the earliest possible deadlines under one and two wrong answers even when every available read is allowed. At these **same** deadlines, the minimum worst-case reads are:

| Wrong answers allowed | Earliest deadline | Fixed menu chosen per fiber | Adaptive chronological reads |
|---:|---:|---:|---:|
| 1 | 26 | 9 | **7** |
| 2 | 28 | 15 | **12** |

The adaptive improvement is not merely waiting longer. It changes which future phases are queried in response to answers, at the earliest feasible finish time. As a check, the 11-mask fiber alone requires at least seven reads with one lie by the binary volume bound: 11·(1+6)>2^6.

## Exact certificates

For the fixed side, the menu must cover each pair of codewords at least 2t+1 times with a separating phase. Search the uncovered pair with the fewest ways to supply its remaining quota. Every feasible solution must use some available separating phase for that pair. The branches pick the first used phase among those still available, then forbid earlier choices in later branches. Prune only by remaining quota, or when the sum of deficits exceeds the remaining read budget times the largest number of deficits any one phase could cover.

For feedback, encode the possible candidates by a list of bitmasks indexed by how many lies each candidate can still afford. A matching answer leaves a candidate at the same level; a mismatch moves it one lower. At each phase either skip it or read and require *both* possible answer branches to be solvable. A uniform phase can be skipped without loss. The two optional pruning bounds are exact: pairwise available distance must exceed the sum of the pair's remaining lies; and the sum of binary Hamming volumes for the live states cannot exceed the number of binary transcripts of the remaining length. The latter applies even with early stopping by padding all branches to the full allowed length.

Start with the source note's replay through the line checking the fiber census, but stop before `const v=menus(d.Z)`. Append this standalone verifier (the source prefix supplies `d.Z`). It enumerates the optimum on every relative fiber, comparing both improved costs and the complete histograms.

```js
function solveType(o,T,d,B){
 const pairs=[];
 for(let j=0;j<o.n;j++)for(let i=0;i<j;i++){
   let s=0;for(let t=0;t<T;t++)if(((o.H[t]>>i)^(o.H[t]>>j))&1)s|=1<<t;
   if(!pairs.includes(s))pairs.push(s);
 }
 const pop=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24};
 const F=(1<<T)-1;
 let blocked=new Set();
 function dfs(S,X,k){
  if(blocked.has(S+","+X))return -1;
  let best=0,bs=Infinity,req=0;
  let def=0;const total=new Int16Array(T);
  for(const P of pairs){
   const r=d-pop(S&P);if(r<=0)continue;const A=P&~(S|X),n=pop(A);
   if(n<r||r>k)return -1;
   let v=1;for(let j=1;j<=r;j++)v=v*(n+1-j)/j;
   if(v<bs){best=A;bs=v;req=r;}
   def+=r;for(let q=A;q;q&=q-1)total[31-Math.clz32(q&-q)]++;
  }
  if(bs===Infinity)return S;
  if(def>k*Math.max(...total))return -1;
  let left=best;
  while(left){const b=left&-left;left^=b;
    const v=dfs(S|b,X,k-1);if(v>=0)return v;
    X|=b;if(pop(left)<req)break;
  }
  blocked.add(S+","+X);return -1;
 }
 return dfs(0,0,B);
}

function adaptive(o,T,t,B){
 const n=o.n, U=(1<<n)-1,H=o.H.slice(0,T), mask=Array.from({length:n},(_,i)=>1<<i);
 const pop=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24};
 const dist=Array.from({length:T+1},()=>new Uint8Array(n*n));
 for(let j=T-1;j>=0;j--)for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)
  dist[j][a*n+b]=dist[j+1][a*n+b]+(((H[j]>>a)^(H[j]>>b))&1);
 const vol=Array.from({length:B+1},(_,k)=>{let c=1,s=0;return Array.from({length:t+1},(_,r)=>{s+=c;c=c*(k-r)/(r+1);return s})});
 const M=new Map();
 function rec(j,k,S){
   const live=S.reduce((a,b)=>a|b,0);if(!(live&(live-1)))return true;
   if(!k||j===T)return false;k=Math.min(k,T-j);
   if(S.reduce((a,b,i)=>a+pop(b)*vol[k][i],0)>2**k)return false;
   let rem=Array(n).fill(-1);S.forEach((w,i)=>{for(let z=w;z;z&=z-1)rem[31-Math.clz32(z&-z)]=i;});
   for(let a=0;a<n;a++)if(rem[a]>=0)for(let b=a+1;b<n;b++)if(rem[b]>=0&&dist[j][a*n+b]<=rem[a]+rem[b])return false;
   const key=[j,k,...S].join();if(M.has(key))return M.get(key);
   const h=H[j]&live;
   const nxt=(ok)=>S.map((m,s)=>(m&ok)|((S[s+1]||0)&~ok));
   let ans=false;
   if(h&&h!==live){ans=rec(j+1,k-1,nxt(h))&&rec(j+1,k-1,nxt(live^h));}
   if(!ans&&(T-j>k||!h||h===live))ans=rec(j+1,k,S);
   M.set(key,ans);return ans;
 }
 return rec(0,B,[...Array(t).fill(0),U]);
}

function hist(cost){
 const h={};for(const x of d.Z){const k=cost(x);h[k]=(h[k]||0)+1;}return h;
}
for(const [T,t,f,a,F,A] of [
 [26,1,9,7,{6:21,7:131,8:255,9:55},{6:246,7:216}],
 [28,2,15,12,{9:5,10:27,11:65,12:127,13:193,14:36,15:9},{9:104,10:262,11:87,12:9}]
]){
 const u=hist(x=>{for(let k=0;k<=f;k++)if(solveType(x,T,2*t+1,k)>=0)return k;throw Error("fixed bound");});
 const v=hist(x=>{for(let k=0;k<=a;k++)if(adaptive(x,T,t,k))return k;throw Error("adaptive bound");});
 if(JSON.stringify(u)!==JSON.stringify(F)||JSON.stringify(v)!==JSON.stringify(A))throw Error("profile");
}
```

These are exact query costs for the prepared parity fibers. They do not estimate the unsigned edge, reconstruct a prime history, or prove Gilbreath's conjecture.