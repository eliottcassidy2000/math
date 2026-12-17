# The quadratic shared-clock deadline is sharp through rank ten

For two flagged erasures, the [adjacent-rank theorem and all-rank replay through eight](https://github.com/eliottcassidy2000/math/blob/d4c3240466168b05bdbe750d14653cbb9aa1fbee/research/heraclitus-project03-shared-adjacent-ranks-two-erasures-quadratic-height.md) give a universal lower bound M(M−1) at M+2 reads. With every local rank up to M present, the bound is also attained at **M=9 (11 reads, height 72)** and **M=10 (12 reads, height 90)**.

In both certificates the no-erasure prefix is simply 1,…,M−2. It already covers all ranks ≤M−2; the last two successful reads handle the reserved rows and the missing rank-(M−1) column. The nontrivial certificates are first erasures *inside* that prefix. The replay forces the prefix, then allows arbitrary random access after one erasure. This cuts the search enough to isolate the pertinent branches. It also omits ranks that divide another tracked rank: covering every residue of the larger automatically covers the smaller. Nothing is assumed about the rank moduli dividing M.

A state records successful and erased time sets. It never deliberately duplicates a successful class mod M: with just M+2 reads, spending the entire two-erasure allowance would then leave too few distinct successful classes. A state is winning only if both the success and erasure successors of some fresh query win; a rank class with no surviving candidate after all remaining erasures provides an exact pruning rule. The replay checks a constructive upper bound, and the proved adjacent-pair obstruction supplies the matching lower bound. It does not prove the fixed prefix works at all ranks.

```js
function solve(M,e,H,ranks=Array.from({length:M-1},(_,i)=>i+2)){
 const N=H+1, ALL=(1n<<BigInt(N))-1n,R=ranks.filter(r=>r!==M && M%r && !ranks.some(t=>t>r&&t%r===0)), masks=R.map(r=>(1<<r)-1);
 const P=Array.from({length:N},(_,i)=>R.map(r=>1<<(i%r)));
 const CL=Array.from({length:M},(_,i)=>Array.from({length:N},(_,j)=>j).filter(t=>t%M===i).reduce((s,t)=>s|(1n<<BigInt(t)),0n));
 const RM=R.map(r=>Array.from({length:r},(_,i)=>Array.from({length:N},(_,j)=>j).filter(t=>t%r===i).reduce((s,t)=>s|(1n<<BigInt(t)),0n)));
 const pop=x=>{let z=0;while(x){x&=x-(typeof x==='bigint'?1n:1);z++;}return z};
 const memo=new Map();
 function go(G,E,A,C,k,h){
    if(k===0)return C.every((x,i)=>x===masks[i]);
    let key=G+":"+E;if(memo.has(key))return memo.get(key);
    const fail=()=>{memo.set(key,false);return false;};
    if(C.some((x,i)=>pop(masks[i]^x)>k))return fail();
    let V=ALL&~(G|E);
    for(let r=0;r<M;r++)if((A>>r&1)!==0)V&=~CL[r];else if(pop(V&CL[r])<=h)return fail();
    for(let i=0;i<R.length;i++)for(let j=0;j<R[i];j++)if((C[i]>>j&1)===0&&pop(V&RM[i][j])<=h)return fail();
    const Q=[];
    for(let n=0;n<N;n++)if(V>>BigInt(n)&1n){
      const score=C.reduce((m,x,i)=>m+((x&P[n][i])===0?Math.pow(5,pop(masks[i]^x)-k+3):0),0);
      Q.push([n,score]);
    }
    Q.sort((a,b)=>b[1]-a[1]||Math.abs(a[0]-H/2)-Math.abs(b[0]-H/2));
    for(const [n] of Q){
 if(h===2&&k>2&&n!==M-k+1)continue;
      if(h&&!go(G,E|1n<<BigInt(n),A,C,k,h-1))continue;
      if(!go(G|1n<<BigInt(n),E,A|1<<(n%M),C.map((x,i)=>x|P[n][i]),k-1,h))continue;
      memo.set(key,n+1);return n+1;
    }
    return fail();
 }
 let ok=go(0n,0n,0,R.map(()=>0),M,e);
 return [!!ok,ok?ok-1:null,memo.size];
}


for(const [m,h,visited] of [[9,72,7712],[10,90,81900]]){
 const a=solve(m,2,h);
 if(a.join()!==[true,1,visited].join())throw Error([m,a]);
}
```
