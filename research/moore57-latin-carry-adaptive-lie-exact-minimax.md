# Exact adaptive lie budgets for the Latin carry charts

2026-12-16. The [fixed carry tariff](https://github.com/eliottcassidy2000/math/blob/7ff8129d0f75af44e153bc155a705c54098887f3/research/moore57-six-star-latin-noisy-fixed-carry-budgets.md) leaves room for feedback. In the same named-chart model, with no erasures and repeats allowed, the exact adaptive budgets for up to three wrong answers in the punctured chart are **4, 8, 12, 16** (zero through three lies). For the full six-bit chart, the exact one-lie budget is **12**, closing the [11-versus-12 gap](https://github.com/eliottcassidy2000/math/blob/249863638ef5e39322f69fa3ed1f98e3704a5a56/research/moore57-six-bit-latin-adaptive-one-fault-eleven-to-twelve.md). One lie therefore costs 8 versus 12 with feedback, instead of 10 versus 18 with fixed carry questions. These are reported-answer faults, not physical graph faults.

## Exact finite proof

The punctured model has three independent bits; the full model has six, arranged as two per bundle. A nonconstant allowed query is a conjunction of two literals from different bundles. Every such pair of literals is available in the named chart. The state of an adaptive protocol is the list of sets M_j of possible assignments that have disagreed with exactly j replies so far. Asking a query of acceptance set Q, and receiving 1, sends M_j to (M_j intersect Q) union (M_(j-1) outside Q), where M_(-1) is empty; a 0 exchanges Q and its complement. Disagreements beyond the allowed budget are dropped. These updates are exact even under adaptive adversarial lies.

A node is won when at most one assignment remains. Otherwise it is won at depth r exactly when some allowed query wins on both answer branches at r-1. A query constant on all remaining candidates can be skipped: the unanimous answer leaves the entire state unchanged. The only other pruning is the binary sphere bound: with r steps remaining, a candidate in M_j contributes sum_{k<=e-j} binom(r,k) viable transcripts. These transcripts are distinct even for an adaptive protocol (their disagreements are reconstructed from the candidate and transcript), so the sum across candidates cannot exceed 2^r. The implementation below exhausts every feasible query branch and uses memoization only on identical states. Full depth 11 returned false after 47,953 calls; full depth 12 returned true after 1,099 calls. The numerical progression of punctured budgets beyond three lies is not asserted.

## Replay

```js
function solve(n,E,maxDepth){const N=1<<n, ALL=(1n<<BigInt(N))-1n, Q=[];for(let a=0;a<n;a++)for(let b=a+1;b<n;b++){if(n===6&&a%3===b%3)continue;for(let v=0;v<4;v++){let m=0n;for(let x=0;x<N;x++)if(((x>>a&1)+2*(x>>b&1))===v)m|=1n<<BigInt(x);Q.push(m);}}
const pc=x=>{let c=0;while(x){x&=x-1n;c++;}return c;};const bin=(n,k)=>{let x=1;for(let i=1;i<=k;i++)x=x*(n-i+1)/i;return x;};let outcomes=[];
for(let h=1;h<=maxDepth;h++){let memo=new Map(),calls=0,W=Array.from({length:h+1},(_,r)=>Array.from({length:E+1},(_,j)=>Array.from({length:Math.min(r,E-j)+1},(_,k)=>bin(r,k)).reduce((a,b)=>a+b,0)));const wt=(M,r)=>M.reduce((s,x,i)=>s+pc(x)*W[r][i],0);
function rec(M,r){calls++;let union=M.reduce((x,y)=>x|y,0n);if(!(union&(union-1n)))return true;if(!r||wt(M,r)>2**r)return false;let key=r+"|"+M.join(",");if(memo.has(key))return memo.get(key);let candidates=[];for(let j=0;j<Q.length;j++){let q=Q[j],qb=ALL^q;if(!(q&union)||!(qb&union))continue;let fs=M.map((x,i)=>(x&q)|(i?M[i-1]&qb:0n)),zs=M.map((x,i)=>(x&qb)|(i?M[i-1]&q:0n));let w=wt(fs,r-1),v=wt(zs,r-1);if(w<=2**(r-1)&&v<=2**(r-1))candidates.push(w>v?[w,fs,zs]:[v,zs,fs]);}
candidates.sort((a,b)=>a[0]-b[0]);let win=candidates.some(([w,F,Z])=>rec(F,r-1)&&rec(Z,r-1));memo.set(key,win);return win;}
let win=rec([ALL,...Array(E).fill(0n)],h);outcomes.push([h,win,calls,memo.size]);if(win)break;}return outcomes;}
for (const [bits,e,want] of [[3,0,4],[3,1,8],[3,2,12],[3,3,16],[6,1,12]]) {
 const rows=solve(bits,e,want);
 if (!rows.at(-1)[1] || rows.at(-1)[0]!==want) throw Error(JSON.stringify(rows));
 console.log(bits,e,rows);
}
```
