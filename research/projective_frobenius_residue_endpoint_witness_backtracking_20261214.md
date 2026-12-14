# Backtracking in Frobenius size support: a cycle-length certificate, not just a yes

The [largest-prime endpoint decoder](https://github.com/eliottcassidy2000/math/blob/8fa633cbc25b6d66ea597e03d37b8a35dadd7bdf/research/projective_frobenius_per_residue_interval_and_linear_stock_decoder_20261214.md) decides whether a specified number of unmarked sites can form a Frobenius-invariant bank. Here is a constructive extension: on yes, return the **number of cycles of each exact length** to use. On no, return the missing residue or the lower and upper endpoints excluding the requested size. After storing the prefix endpoint tables, each constructive query uses at most one residue scan per stock and a greedy pass over the divisors of the extension degree. This also works for the [radical reservoirs](https://github.com/eliottcassidy2000/abstract-structures/blob/b1776aa61426b9ad5782287ebd1d9349280bd395/cards/marked-ray-escape/frobenius-all-prime-residue-intervals.md), where denominations need not be coprime to the modulus.

## General bounded reservoir decoder

Suppose there is one main stock \(R[0,B_0]\) and other stocks \(s_i[0,B_i]\), with all bounds nonnegative integers. Put \(g_i=\gcd(R,s_i)\), \(\ell_i=R/g_i\) and \(d_i=s_i/g_i\). A sufficient overlap condition is
\[
 B_0\ge\sum_i d_i.
\]
With the main stock always included, every prefix of the other stocks has interval support in each active residue modulo \(R\). Indeed choose the least nonnegative remainders \(a_i<\ell_i\) of the non-main stock coordinates. Each fixed remainder tuple starts at \(\sum_i s_i a_i\), then adds \(R\) times the main interval and the bounded steps \(d_i\). Since each \(d_i\le B_0\), adding these bounded steps successively preserves an interval. Two starts in one residue differ by fewer than \(\sum_i d_i\) steps of size \(R\), so the main stock also joins the intervals from different tuples. The weaker point that only the final support is an interval would not suffice to backtrack.

For a prefix with total mass \(M\), let \(L_u\) be its least attained size in residue \(u\), infinite for a missing residue. Its upper endpoint is \(M-L_{(M-u)\bmod R}\). Lower endpoints under a new stock of denomination \(s\) need only the remainders \(0\le i\le\min(B,\ell-1)\). The permutation \(x\mapsto x+s\) decomposes the residue table into \(g\) cycles of length \(\ell\). On one cycle, with coordinates \(x_j=x_0+sj\bmod R\), the update has the form
\[
 L'_{x_j}=s j+\min_{j-\min(B,\ell-1)\le t\le j}(L_{x_t}-s t).
\]
Here \(L\) is periodically indexed but the linear term is not. One monotone deque per cycle gives \(O(R)\) arithmetic operations per stock. At largest-prime modulus this is the same endpoint complexity as the existing decoder. At the more general modulus it also works when \(s\) is not invertible.

## Decode a target \(k\)

Work backward through the prefix tables. At a stock \(s\), try each of \(i=0,\ldots,\min(B,\ell-1)\). Let \(y=k-si\) and read the **preceding** interval \([L,U]\) in the residue of \(y\). The full stock coordinate is \(i+\ell j\), so the predecessor is \(y-Rd j\). Therefore any integer
\[
 \max\!\left(0,\left\lceil\frac{y-U}{Rd}\right\rceil\right)
 \ \le j\le\
 \min\!\left(\left\lfloor\frac{B-i}{\ell}\right\rfloor,
             \left\lfloor\frac{y-L}{Rd}\right\rfloor\right)
\]
is a witness at this step. A nonempty interval is guaranteed for some \(i\) because the current target was already attained. Store the full coordinate, not just its least residue representative, and update \(k\) to the predecessor. The final residual is taken from the main stock. Query time is \(O(\sum_i R/g_i)\) arithmetic operations, with \(O(R)\) operations per prefix for preprocessing. Storing all prefixes uses \(O(R)\) entries per stock. Integer bit sizes and the work of obtaining the field factorization and cycle capacities are separate from these operation counts.

For the largest-prime stocks, capacities satisfy the overlap condition by the [largest-prime stock theorem and interval estimate](https://github.com/eliottcassidy2000/math/blob/8fa633cbc25b6d66ea597e03d37b8a35dadd7bdf/research/projective_frobenius_per_residue_interval_and_linear_stock_decoder_20261214.md); with one prime, only the optional free-unit stock precedes it and at least one main coin exists. A stock for prime \(p\) is measured in units of \(p\). Its constituent exact lengths divided by \(p\) fill a bounded interval, by the [prime stock proof](https://github.com/eliottcassidy2000/abstract-structures/blob/5b53a8902eba8f30857d122e63784d1202895d67/cards/marked-ray-escape/frobenius-largest-prime-stock-exact-all-degrees.md). Recover the counts in that stock by taking the largest scaled length \(w\) greedily, as many copies as possible without exceeding either the target or the available count. If not all copies are taken, the residual is at most \(w-1\), which the earlier stock can cover; if all are taken, the total-capacity inequality covers the residual. The same argument works recursively. A cycle-length certificate is a count of abstract cycles from the actual inventory; printing or constructing a list of actual field elements may take time proportional to the requested bank size.

## Replay and a genuinely large target

The replay compares the recovered certificate or rejection against 81,564 explicit support queries, including composite-modulus synthetic reservoirs and uncovered sizes. Over \(\mathbf F_{2^{2310}}\) with all rational sites reserved, target \(10^{100}+7\) needs just eleven residue slots per prefix. One certificate is a single cycle of each length \(2,6,66,231,462\), plus \((10^{100}-760)/2310\) cycles of length \(2310\). The field inventory is computed by subtracting proper-subfield masses on the divisor lattice, not by scanning field points.

```js

const gcd=(a,b)=>b?gcd(b,a%b):a;
function prepare(R,reservoirs){
 const mod=x=>Number((x%BigInt(R)+BigInt(R))%BigInt(R));
 const only=reservoirs.filter(([s])=>s===R);if(only.length!==1)throw Error("one R stock required");
 const C0=BigInt(only[0][1]), order=reservoirs.filter(([s])=>s!==R);
 if(C0<BigInt(order.reduce((n,[s])=>n+s/gcd(s,R),0)))throw Error("overlap reserve too small");
 let F=Array(R).fill(null);F[0]=0n;const stages=[{F,M:C0*BigInt(R)}];
 for(const [s,cap] of order){
  const g=gcd(s,R),S=BigInt(s),L=R/g,C=BigInt(cap), b=Number(C<BigInt(L)?C:BigInt(L-1));
  const G=Array(R).fill(null);
  for(let r=0;r<g;r++){
   const Q=[];let h=0;
   for(let j=-b;j<L;j++){
    while(h<Q.length&&Q[h][0]<j-b)h++;
    const a=F[(r+s*((j+L)%L))%R];
    if(a!==null){
     const w=a-S*BigInt(j);
     while(Q.length>h&&Q.at(-1)[1]>=w)Q.pop();
     Q.push([j,w]);
    }
    if(j>=0&&h<Q.length)G[(r+s*j)%R]=Q[h][1]+S*BigInt(j);
   }
  }
  F=G;stages.push({F,M:stages.at(-1).M+S*C});
 }
 function bounds(j,u){
  const {F,M}=stages[j],a=F[u],b=F[mod(M-BigInt(u))];
  return a===null?null:[a,M-b];
 }
 function witness(x){
  x=BigInt(x);
  const J=order.length,f=bounds(J,mod(x));if(!f||x<f[0]||x>f[1])return null;
  const counts={};
  for(let j=J;j>0;j--){
   const [s,c]=order[j-1],S=BigInt(s),C=BigInt(c),g=gcd(s,R),L=BigInt(R/g),step=BigInt(s/g);
   let ok=false;
   for(let i=0n;i<L&&i<=C;i++){
    const y=x-S*i, f=bounds(j-1,mod(y));if(!f)continue;
    const a=y>f[1]?((y-f[1])/BigInt(R)+step-1n)/step:0n, z=(C-i)/L;
    if(y<f[0])continue;
    const b=((y-f[0])/BigInt(R))/step;
    if(a>z||a>b)continue;
    counts[s]=i+L*a;x=y-BigInt(R)*step*a;ok=true;break;
   }
   if(!ok)throw Error("lost a witness");
  }
  counts[R]=x/BigInt(R);
  return counts;
 }
 return {stages,witness,bounds};
}
function check(R,A){
 let B=new Set([0]);
 for(const [s,c] of A){
   const N=new Set();for(let i=0;i<=c;i++)for(const x of B)N.add(x+s*i);B=N;
 }
 const W=prepare(R,A),M=A.reduce((a,[s,c])=>a+s*c,0);
 for(let x=-1;x<=M+1;x++){
  const w=W.witness(x);if(!!w!==B.has(x))throw Error("support mismatch");
  if(w&&(A.some(([s,c])=>w[s]<0n||w[s]>BigInt(c))||A.reduce((t,[s])=>t+BigInt(s)*w[s],0n)!==BigInt(x)))throw Error("invalid witness");
 }
 return M+3;
}
function replay(){
 let n=0,seed=307;const rand=k=>(seed=(Math.imul(seed,1664525)+1013904223)>>>0)%k;
 for(const R of [2,6,10,30,42,70,210]){
  const div=Array.from({length:R-1},(_,i)=>i+1).filter(s=>R%s===0);
  for(let rep=0;rep<12;rep++){
   const A=[[R,div.length+rand(5)],...div.map(s=>[s,rand(7)])];n+=check(R,A);
  }
 }
 n+=check(6,[[6,9],[2,1],[3,2],[1,2]]);
 n+=check(11,[[11,30],[2,4],[3,7],[5,3],[7,8],[1,2]]);
 const A=[[30,10n**100n],[2,10n**60n],[3,0n],[5,10n**24n],[1,1n]];
 const W=prepare(30,A);
 const x=10n**100n+7n, w=W.witness(x);
 if(!w||A.reduce((t,[s])=>t+BigInt(s)*w[s],0n)!==x)throw Error("binary-size query");
 return n;
}
function field(q,D,primes,h,k){
 q=BigInt(q); const P=primes.at(-1), byPrime=Object.fromEntries(primes.map(p=>[p,[]]));
 const exact=[];
 for(let d=1;d<=D;d++)if(D%d===0){
  let a=q**BigInt(d);for(const [f,V] of exact)if(d%f===0)a-=V;
  if(a%BigInt(d)!==0n)throw Error("noninteger site period");
  exact.push([d,a]);
  if(d>1)byPrime[primes.filter(p=>d%p===0).at(-1)].push([d,a/BigInt(d)]);
 }
 const stocks=[[1,BigInt(h)],...primes.map(p=>[p,byPrime[p].reduce((x,[d,a])=>x+BigInt(d/p)*a,0n)])];
 const W=prepare(P,stocks), v=W.witness(k);if(!v)return null;
 const out={1:v[1]};
 for(const p of primes){
  let rem=v[p];
  for(const [d,a] of byPrime[p].reverse()){
   const t=BigInt(d/p),b=rem/t,C=b<a?b:a;out[d]=C;rem-=t*C;
  }
  if(rem!==0n)throw Error("failed within-stock greedy");
 }
 if(Object.entries(out).reduce((a,[d,v])=>a+BigInt(d)*v,0n)!==BigInt(k))throw Error("wrong witness size");
 return out;
}

if(replay()!==81564)throw Error("support census");
const k=10n**100n+7n, w=field(2,2310,[2,3,5,7,11],0,k);
if(w[2310]!==((10n**100n-760n)/2310n))throw Error("field witness");
```
