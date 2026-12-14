# A logarithmic guard bank for square-sum multigraph subdivisions

The [sharp fixed-hub divisor height theorem](https://github.com/eliottcassidy2000/math/blob/6daab5213cf6d48f0e9258a1fbda77fb28f860f8/research/ramanujan_square_sum_parallel_ports_sharp_divisor_height_20261214.md) initially assigns one prime to each named pair of hubs. That quadratic count of guard primes is unnecessary. A binary separating family gives **O(log n) guard primes**, while using the same balanced divisors for every pair. In the notation of that theorem, for n≥2 and m≥1 put a=log(n+2), b=log(m+2). Then
```
log H_n(m) = O(a log(a+2) + b log(a+b+2)).
```
In particular the sharp asymptotic log H_n(m)∼log m·log log m/log 2 holds throughout the regime **n=m^{o(1)}**, with n≥2. The result is about growing multiplicity; for bounded multiplicity the existing polynomial-in-n construction can be better.

## Binary selectors instead of pair-specific primes
We need ℓ binary columns on the hubs so that for every distinct i,j,h there is a column with bits 0,0,1 respectively. With independent entries that are 1 with probability 1/3, a prescribed triple has a 0,0,1 certificate with probability 4/27 in each column. The union bound over at most n³ triples is less than one for ℓ=ceil(30 log(n+1)), since n³(23/27)^ℓ<1. Thus such a bank exists; it can also be selected by conditional expectations applied to the number of uncertified triples.

Assign a distinct odd prime q_l to column l, and prescribe A_i≡5 mod q_l² when the bit is 0, and A_i≡5+r_l otherwise, with r_l a quadratic nonresidue modulo q_l. Use M coprime to all guards, T=8∏q_l², and the same CRT and lift A_i=M L b_i+5 with L=(1+(n+1)T)² and b_i∈[iT,(i+1)T) as in the fixed-hub theorem. For endpoints i,j let Q_ij be the product of the primes whose bits on both endpoints are zero. Then A_j−A_i divisible by 8Q_ij². In the earlier port formula replace q_e by Q_ij: use c_ij=(A_j−A_i)/(4Q_ij² M), take v a balanced divisor of M, and set u=c_ij M/v and B_ij(v)=Q_ij²(u−v)²−A_i. Both named roots are divisible by every prime of Q_ij. For an outsider h, choose the 0,0,1 coordinate guaranteed by the family; its sum with the port is the nonresidue r_l modulo q_l. All the positivity, distinctness, and mod-8/mod-16 guards stay unchanged. The proof does not require that −r_l be a nonresidue: it uses the **oriented** 0,0,1 selector only.

This gives a literal dictionary to cover-free families from group testing: an outsider's 1 must survive the union of the two endpoint supports. The same guard can exclude many unrelated outsiders for many ports. It does not turn the arithmetic upper bound into a theorem about the asymptotic constants for ordinary simple graphs.

## Height
Use the first ℓ odd primes for guards and the next k=ceil(log₂(4m)) for M. By the [standard nth-prime estimate](https://doi.org/10.1215%2Fijm%2F1255631807), log T=O(ℓ log(ℓ+2)) and the largest prime P used has log P=O(log(ℓ+k+2)). Thus log M≤k log P. Balanced divisors have log-width Δ≤ceil(√k)log P, so the port height bound has log O(log(n+2)+log T+log M+Δ), giving the stated joint estimate. When n=m^{o(1)}, ℓ=o(k), the k primes used for M have log product (1+o(1))k log k, and log T+log n=o(k log k); the divisor-count lower bound is independent of n and finishes the sharp result.

## Integer replay
The sampled guards are verified before use and reduced by deleting redundant columns. The replay checks 2,761,404 pair sums. For 12 hubs with 29 ports per pair it uses 17 guards after reduction, versus 66 in the pair-specific construction.

```js
function primes(n){
 const P=[];for(let p=3;P.length<n;p+=2)if(P.every(q=>q*q>p||p%q))P.push(p);return P.map(BigInt);
}
function mod(x,m){const r=x%m;return r<0n?r+m:r;}
function inv(x,m){
 let a=mod(x,m),b=m,s=1n,t=0n;
 while(b){const q=a/b;[a,b]=[b,a-q*b];[s,t]=[t,s-q*t];}
 if(a!==1n)throw Error("inverse");return mod(s,m);
}
function isqrt(n){
 if(n<2n)return n;let a=1n<<BigInt((n.toString(2).length+1)>>1);
 for(;;){const b=(a+n/a)>>1n;if(b>=a)return a;a=b;}
}
function power(a,k,p){let r=1n;for(;k;k>>=1n,a=a*a%p)if(k&1n)r=r*a%p;return r;}
function make(n,m){
 const e=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)e.push([i,j]);
 const G=[],mark=[];
 let seed=911+n;
 function rand(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed>>>8;}
 for(let l=0;l<Math.ceil(30*Math.log(n+1));l++)G.push(Array.from({length:n},()=>+(rand()%3===0)));
 const good=(G)=>e.every(([i,j])=>Array.from({length:n},(_,h)=>h).every(h=>h===i||h===j||G.some(b=>!b[i]&&!b[j]&&b[h])));
 if(!good(G))throw Error("binary selector");
 for(let l=G.length-1;l>=0;l--){const Z=G.filter((_,i)=>i!==l);if(good(Z))G.splice(l,1);}
 const k=Math.ceil(Math.log2(4*m)),P=primes(G.length+k),Q=P.slice(0,G.length),R=P.slice(G.length);
 let div=[1n],M=1n;for(const p of R){div.push(...div.map(x=>x*p));M*=p;}
 const W=R[R.length-1]**BigInt(2*Math.ceil(Math.sqrt(k)));
 const F=div.filter(r=>r*r<=M&&r*r*W>=M).slice(0,m);if(F.length!==m)throw Error("balanced divisor count");
 const T=Q.reduce((w,p)=>w*p*p,8n),L=(1n+BigInt(n+1)*T)**2n;
 const nr=Q.map(p=>{let a=1n;while(power(a,(p-1n)/2n,p)===1n)a++;return a;});
 const hub=Array.from({length:n},(_,h)=>{
  let b=0n,S=8n;for(let l=0;l<G.length;l++){
   const p=Q[l]*Q[l],c=G[l][h]?mod(nr[l]*inv(M,p),p):0n;
   b+=S*mod((c-b)*inv(S,p),p);S*=p;
  }
  return M*L*(b+BigInt(h)*T)+5n;
 });
 const vertices=hub.map(x=>[x,-1,-1]);
 e.forEach(([i,j])=>{
  const q=Q.reduce((u,p,l)=>G[l][i]||G[l][j]?u:u*p,1n);
  if((hub[j]-hub[i])%(8n*q*q))throw Error("guard divisibility");
  const d=(hub[j]-hub[i])/(4n*q*q);
  for(const r of F){
   const s=d/r,y=q*(s-r);if(y<=0n||y*y-hub[i]<=0n||d%r)throw Error("port formula");
   vertices.push([y*y-hub[i],i,j]);
  }
 });
 return [vertices,G.length];
}
let checks=0,fixtures=[];
for(const n of [2,3,4,5,8,12])for(const m of [1,2,3,5,12,29]){
 const [A,l]=make(n,m);
 if(A.length!==n+m*n*(n-1)/2||new Set(A.map(x=>x[0])).size!==A.length)throw Error("inventory");
 for(let j=0;j<A.length;j++)for(let i=0;i<j;i++){
   const c=A[i][0]+A[j][0],z=isqrt(c),want=i===A[j][1]||i===A[j][2];if((z*z===c)!==want)throw Error("not induced");
   checks++;
 }
 if(m===29)fixtures.push([n,l,A.length,A.reduce((a,b)=>a>b[0]?a:b[0],0n).toString().length]);
}
console.log({checks,fixtures});
```
