# Two-apex tournament blocks: eight adaptive reads with one lie

In the [two-apex mean model](https://github.com/eliottcassidy2000/math/blob/4cf11764f7c9106bab01549e333ccf8805c8cb7b/research/tournament-two-apex-four-by-two-mean-and-asymptotic-bank.md), fix three old labels with all old arcs trusted, and two new vertices u,v. The six contact bits are x_i,y_i; their mutual bit is w. The block can have w supplied accurately or include w in what must be reconstructed. The signless seams give exactly these fifteen distinct queries up to an additive old-board constant:

- x_i+x_j or y_i+y_j, for i<j;
- x_i+x_j+y_i+y_j, for i<j;
- x_i+y_j+w, for i≠j.

All are reduced mod 4, including the rectangle. For a single-row query the unused third old label is the fourth label of its seam. A mixed seam subtracts one trusted old bit; a rectangle has none. An already known w is then subtracted in the mixed queries. The error model permits one arbitrary wrong residue within this block. No exact upgrade is used.

**Exact block budgets.** In the clean uniform model the means are 61/16 for six unknown contacts with w supplied, and 65/16 for seven unknown bits with w not supplied. Each mean is achieved at worst depth five. Against one error both versions take exactly **eight adaptive reads**: depth seven fails even if repeats are permitted, while depth eight succeeds with no repeats. A fixed distinct bank against one error needs **eleven** reads in either version. Against one erasure the fixed prices are seven (w known) and eight (unknown). These are block results conditional on the trusted old board, not all-order fault-optimality claims.

The [four-old-label clean block](https://github.com/eliottcassidy2000/math/blob/4cf11764f7c9106bab01549e333ccf8805c8cb7b/research/tournament-two-apex-four-by-two-mean-and-asymptotic-bank.md) has the better asymptotic clean coefficient 313/512. The three-old-label block avoids charging a separate mutual-arc setup: solve its first block with w unknown, then use it in every remaining block. The one-lie version with w unknown matters at exactly this first block.

## Exact decision recursion

For clean expected cost, a candidate set S costs |S| for the next query, plus the optimum total for each residue class. Keep the least maximum depth among ties in total. This is exact by induction on strict candidate subsets.

For one lie, keep disjoint sets X (candidates agreeing with all replies) and Y (candidates disagreeing once). If the chosen answer class is A, update to (X∩A, (Y∩A)∪(X∖A)). A leaf is safe exactly when |X∪Y|≤1. With r reads remaining, discard a state when |X|(1+3r)+|Y|>4^r: every X candidate may give the truthful transcript or spend its lie at any one of r positions with three possible wrong symbols, and every Y candidate can produce just the truthful continuation. Early leaves can be padded to full length for this counting argument. Test all feasible next queries and all consistent answers, remembering the used-query mask only in the distinct model. The code checks both variants. For fixed banks, the mask of separating queries for each pair of boards must meet the bank in at least three sites (or two for a single erasure); supersets of minimal separating masks can be dropped.

## Replay
```js
function two(k,wKnown){
 const labels=[],ms=[];const n=2*k+(!wKnown?1:0),N=1<<n,ALL=(1n<<BigInt(N))-1n;
 function Q(mask,label){const a=[0n,0n,0n,0n];for(let i=0;i<N;i++){let s=i&mask,v=0;for(;s;s&=s-1)v++;a[v%4]|=1n<<BigInt(i);}ms.push(a);labels.push(label);}
 for(let i=0;i<k;i++)for(let j=i+1;j<k;j++){Q((1<<i)|(1<<j),"xx "+i+j);Q((1<<k+i)|(1<<k+j),"yy "+i+j);Q((1<<i)|(1<<j)|(1<<k+i)|(1<<k+j),"rect "+i+j);}
 for(let i=0;i<k;i++)for(let j=0;j<k;j++)if(i!==j)Q((1<<i)|(1<<k+j)|(!wKnown?1<<(n-1):0),"mix "+i+j);
 const M=new Map();
 function pop(s){let t=0;for(;s;s&=s-1n)t++;return t;}
 function best(s){if((s&(s-1n))===0n)return [0,0];if(M.has(s))return M.get(s);
  let v=Infinity,depth=Infinity;const size=pop(s);
  for(const a of ms){const b=a.map(m=>m&s);if(b.includes(s))continue;let t=size,d=0;for(const x of b){if(x){const q=best(x);t+=q[0];d=Math.max(d,q[1]+1);}if(t>v)break;}if(t<v||(t===v&&d<depth)){v=t;depth=d;}}
  M.set(s,[v,depth]);return [v,depth];
 }
 const optimum=best(ALL);
 return {n,k,wKnown,total:optimum[0],worstAmongMeanOptimal:optimum[1],mean:optimum[0]/N,states:M.size,next:ms.map((a,i)=>[labels[i],N+a.reduce((t,b)=>t+best(b)[0],0)]).sort((a,b)=>a[1]-b[1]).slice(0,7)};
}
function noisy(known,Rmax=9,repeats=false){
 const N=known?64:128, ms=[],labels=[];
 const ALL=(1n<<BigInt(N))-1n;
 const B=Array.from({length:N},(_,j)=>1n<<BigInt(j));
 function Q(mask,label){const a=[0n,0n,0n,0n];for(let i=0;i<N;i++){let s=i&mask,v=0;for(;s;s&=s-1)v++;a[v%4]|=B[i];}ms.push(a);labels.push(label);}
 for(let i=0;i<3;i++)for(let j=i+1;j<3;j++){Q((1<<i)|(1<<j),"xx "+i+j);Q((1<<3+i)|(1<<3+j),"yy "+i+j);Q((1<<i)|(1<<j)|(1<<3+i)|(1<<3+j),"rect "+i+j);}
 for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(i!==j)Q((1<<i)|(1<<3+j)|(known?0:64),"mix "+i+j);
 function pop(s){let t=0;for(;s;s&=s-1n)t++;return t;}
 const bit=ms.map((_,i)=>1<<i);
 const ans=[];
 for(let R=4;R<=Rmax;R++){
  const memo=new Map();let nodes=0;
  function dfs(x,y,k,used){
   const s=x|y;if(!(s&(s-1n)))return 99;if(!k)return -1;
   if(pop(x)*(1+3*k)+pop(y)>4**k)return -1;
   if(!x&&k===1){for(let i=0;i<ms.length;i++)if(!(used&bit[i])&&ms[i].every(m=>{const t=m&s;return !(t&(t-1n));}))return i;return -1;}
   const ky=[x,y,k,used].join(",");if(memo.has(ky))return memo.get(ky);
   nodes++;const cand=[];
   for(let i=0;i<ms.length;i++)if(!(used&bit[i])){
    const ch=ms[i].map(m=>[x&m,(y&m)|(x&~m)]);
    const l=ch.map(([a,b])=>pop(a)*(3*k-2)+pop(b));const m=Math.max(...l);if(m>4**(k-1)&&ch.some(([a,b],j)=>l[j]>4**(k-1)&&((a|b)&((a|b)-1n))!==0n))continue;
    cand.push({i,ch:ch.sort((a,b)=>(pop(b[0])*(3*k-2)+pop(b[1]))-(pop(a[0])*(3*k-2)+pop(a[1]))),m});
   }
   cand.sort((a,b)=>a.m-b.m);
   for(const {i,ch} of cand)if(ch.every(([a,b])=>dfs(a,b,k-1,repeats?used:(used|bit[i]))>=0)){memo.set(ky,i);return i;}
   memo.set(ky,-1);return -1;
  }
  const win=dfs(ALL,0n,R,0);ans.push({R,win:labels[win]??null,nodes});if(win>=0)return {known,ans};
 }
 return {known,ans};
}

function fixed(k,known){
 const masks=[];
 for(let i=0;i<k;i++)for(let j=i+1;j<k;j++){
  const x=(1<<i)|(1<<j),y=x<<k;masks.push(x,y,x|y);
 }
 for(let i=0;i<k;i++)for(let j=0;j<k;j++)if(i!==j)masks.push((1<<i)|(1<<k+j)|(known?0:1<<2*k));
 const pop=s=>{let n=0;for(;s;s&=s-1)n++;return n;};
 const N=1<<(2*k+!known), Ds=new Set();
 for(let i=0;i<N;i++)for(let j=0;j<i;j++){
  let d=0;masks.forEach((m,q)=>{if(pop(m&i)%4!==pop(m&j)%4)d|=1<<q;});Ds.add(d);
 }
 const D=[...Ds].filter(a=>![...Ds].some(b=>a!==b&&(a&b)===b));
 return [2,3].map(goal=>{let best=masks.length;
  for(let s=0;s<(1<<masks.length);s++)if(pop(s)<best&&D.every(d=>pop(s&d)>=goal))best=pop(s);
  return best;});
}
console.log([two(3,true),two(3,false)]);
console.log([noisy(true,8),noisy(false,8),noisy(true,7,true),noisy(false,7,true)]);
console.log([fixed(3,true),fixed(3,false)]);
```
