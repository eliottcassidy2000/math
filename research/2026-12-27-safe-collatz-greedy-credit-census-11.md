# Exact safe Collatz automaton census through 11 live states

Let p=log(2)/log(3). A finite deterministic safe language accepts only
words whose prefix odd counts stay above p times length. The
[minimum-credit reduction](https://github.com/eliottcassidy2000/each-problem/commit/bb0234e3ca416dbec053d35339d6b3ce82200c63)
maps any K-live-state safe automaton to a greedy credit machine with
at most K marks from the finite set

    C_K={a-bp>=0: 0<=a<=b<K}.

The zero mark is mandatory. A greedy transition adds d-p for d=0,1 and
rounds down to the largest available mark; if none exists, reject.
Adding further marks only increases accepted language by monotonicity
of rounding, so it suffices to search exactly K marks. Trim unreachable
marks, but keep all reachable marks accepting (a safe superlanguage).
The state graph spectral radius gives the exponential word count.

**Exact result:** for every K=7,8,9,10,11 the unique optimal reachable
transition board (up to the BFS relabeling used below) is the grid
with marks 0,(1-p),...,(K-1)(1-p). A 1 rises by one index, capped at
K-1; a 0 drops by two indices or rejects. No irregular credit set
beats or ties its reachable board at these budgets. This extends
the previous K=3..6 census.

| K | mark sets tested | distinct reachable boards | separating rational radius | maximum witness iterations |
|---|---:|---:|---:|---:|
|7|462|66|1.730|20|
|8|3432|204|1.750|22|
|9|24310|707|1.770|26|
|10|293930|2359|1.790|34|
|11|3268760|9648|1.805|42|

For each non-grid board build a positive integral vector v by iterating
I+A on the all-ones vector, where A is the transition adjacency matrix
(rows count the outgoing zero and one arcs, with multiplicity).
Verify strictly (I+A)v < (1+R/1000)v componentwise; this gives
rho(A)<R/1000 by the positive-vector spectral radius bound.
For the grid verify the reverse strict inequality. All integer
comparisons use BigInt. No approximation of p is used: comparing
a-bp to zero is precisely comparing 3^a to 2^b, moving negative powers
to the other side. Thus each greedy transition, the deduplication and
every spectral separating certificate are exact.

Here is the complete executable replay (ordinary JavaScript):

```js
function sign(a,b){let L=3n**BigInt(Math.max(a,0))*2n**BigInt(Math.max(-b,0)),R=3n**BigInt(Math.max(-a,0))*2n**BigInt(Math.max(b,0));return L<R?-1:L>R?1:0}
function cmp(x,y){return sign(x[0]-y[0],x[1]-y[1])}
function check(K,R){const C=[];for(let b=0;b<K;b++)for(let a=0;a<=b;a++)if(sign(a,b)>=0)C.push([a,b]);C.sort(cmp);
const floor=C.map(([a,b])=>[0,1].map(d=>{let j=-1;while(j+1<C.length&&cmp(C[j+1],[a+d,b+1])<=0)j++;return j}));const S=[0],U=new Map;let count=0;
function rec(j){if(S.length===K){count++;let t=[];for(let i=0;i<K;i++)for(let d=0;d<2;d++){let m=K-1;while(m>=0&&S[m]>floor[S[i]][d])m--;t.push(m)}let q=[0];for(let i=0;i<q.length;i++)for(let d=0;d<2;d++){let w=t[2*q[i]+d];if(w>=0&&!q.includes(w))q.push(w)}let u=q.flatMap(v=>[q.indexOf(t[2*v]),q.indexOf(t[2*v+1])]);U.set(u.join(","),u);return}for(let i=j;i<=C.length-(K-S.length);i++){S.push(i);rec(i+1);S.pop()}}
rec(1);
const grid=Array.from({length:K},(_,i)=>[i<2?-1:i-2,Math.min(i+1,K-1)]).flat();let maxiter=0;
if(!U.has(grid.join(",")))throw Error("grid missing");
for(const t of U.values()){let n=t.length/2,v=Array(n).fill(1n),best=t.join(",")==grid.join(","),ok=false;for(let i=0;i<=100;i++){const w=v.map((x,j)=>x+(t[2*j]<0?0n:v[t[2*j]])+(t[2*j+1]<0?0n:v[t[2*j+1]]));if(w.every((x,j)=>best?1000n*x>BigInt(1000+R)*v[j]:1000n*x<BigInt(1000+R)*v[j])){ok=true;maxiter=Math.max(maxiter,i);break}v=w}if(!ok)throw Error("certificate failed "+K+" "+t)}
return {K,count,unique:U.size,R,maxiter}
}
for(const [K,R] of [[7,1730],[8,1750],[9,1770],[10,1790],[11,1805]])console.log(check(K,R));
```

This is a bounded-state result, not a proof that equal-spaced marks
are optimal at every size. In particular the best one-up/two-down grids
have a limiting odds constraint 2/3>p, so they cannot achieve the full
entropy h_2(p) as K grows. The [universal inverse-square entropy tariff](https://github.com/eliottcassidy2000/math/commit/9489629ffdd8b9fb29a0f4e2ce6af717b4d68aad)
and rational-strip construction show the asymptotic design question
must eventually use a finer rational or irregular board. This census
does not classify actual positive Collatz trajectories.
