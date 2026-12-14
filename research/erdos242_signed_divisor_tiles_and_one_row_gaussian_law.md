# Actual Erdős–Straus decomposition counts from signed divisor boxes

The [recent weighted rule](https://github.com/eliottcassidy2000/math/commit/d323a30b7c7a984a22667810a8e316bcb1eacb54) counts occupied residue pairs, not integer decompositions. Counting the signed **prime valuations** before reduction closes that gap. It also gives a simple normal-order and Gaussian law for the number of decompositions at just one first denominator.

## Exact count at a fixed denominator

Let p be prime, x a first denominator with q=4x−p an odd prime distinct from p, and write x=product l_i^e_i. For a unit t modulo q, let F(t) count integer vectors k with −e_i≤k_i≤e_i and product l_i^k_i=t modulo q. The number of unordered triples containing x (with arbitrary other denominators) is exactly

```
C(p,x) = F(−1)/2 + F(−p).
```

Indeed put u=x·product l_i^k_i; this bijects vectors with the positive divisors of x². By (qy−px)(qz−px)=(px)² the first factor has the form p^j u, j=0,1,2. The congruence is u/x=−p^(1−j) modulo q. One congruence forces the other since gcd(px,q)=1. When j=1, swapping y,z negates the vector; its only fixed point would have target 1 rather than −1. When j=0 or 2 the p-adic valuation uniquely selects the j=0 member. The two types are disjoint, and all resulting denominators are positive. The local factorization is standard; see [the same-divisor duality](https://arxiv.org/html/2609.09204v1#S4). Here it is used to retain multiplicity in the exact signed valuation coordinates.

## A disjoint-box lower bound, with actual examples

Choose a coordinatewise core valuation box [−a_i,a_i] inside [−e_i,e_i], whose residue image is the whole unit group. Each translate of the core gives at least one vector of **each** target. There are at least
```
T = product_i floor((2e_i+1)/(2a_i+1))
```
pairwise disjoint translates, obtained by packing intervals on each coordinate. There is no collision between their integer factors, even when the same prime supplies both core and spare exponents. Consequently the fixed row has at least T+ceil(T/2) distinct decompositions. For a partial core, the same proof counts those translates whose adjusted target lies in its image, separately for each target. The [archived Hamilton-spine fiber distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/hamilton-spine-tiling-fibers-and-recursive-state.md) motivated keeping fibers, but no graph theorem is needed in this argument.

For safe q=2r+1, a core containing a nonsquare other than −1 and having the existing square-weighted budget at least r already suffices: its ordinary divisor residue set has more than r elements, so its quotient is the full group. Example: p=18,779,881, x=4,694,976 and q=23. Take core 2⁵·19 inside x=2⁶·3³·11·13·19. It gives T=63 and a lower bound of 95. The exact count is 49+97=146, of the two respective types. The replay verifies the actual triples, not just residue fibers.

## A Gaussian law for just x=(p+3)/4

Let p range uniformly over primes in (X/2,X] with p≡1 mod 4. The same holds in the hard progression p≡1 mod 840. For x=(p+3)/4, let
```
T0 = product_{l≡1 (mod 3)} (2e_l+1),
B  = product_{l≡2 (mod 3)} (2e_l+1),
chi(p) = 1 for p≡1 mod 3, and −1 for p≡2 mod 3.
```
At q=3 the signed parity trace of the l≡2 contribution is (−1)^sum e_l = chi(p), while l≡1 contributes its whole length. Since x≡p mod 3, the two coefficients above give the exact identity
```
C(p,(p+3)/4) = T0 (3B−2−chi(p))/4.
```
If B=1 there is no solution in this row. Otherwise B≥3 and C is within two absolute positive constants of tau(x²). For this single row, with C=C(p,(p+3)/4) and L=log log X,
```
(log max(1,C) − (log 3)L) / ((log 3) sqrt(L))  =>  N(0,1).
```
In particular the typical row supports (log X)^(log 3+o(1)) distinct unordered decompositions. This is not an existence result at every prime.

### Proof of the averaging step

Fix the progression modulus M (4 or 840). For any fixed moment degree h, truncate the count of distinct prime factors to primes l≤Y=X^(1/(4h)) with l not dividing 3M. At most 4h+O_M(1) further distinct factors can occur. For any tuple of h such primes, collapsing duplicates reduces the joint event to one reduced residue class modulo M times their product: p≡1 mod M and p≡−3 mod l for each distinct l. The modulus is ≤M X^(1/4). The [Bombieri–Vinogradov theorem](https://archive.ymsc.tsinghua.edu.cn/pacm_download/117/6385-11511_2006_Article_BF02399204.pdf#page=10) on this range therefore matches the centered moments of the truncated count to independent Bernoulli variables of means 1/(l−1), with an error smaller than any fixed inverse log power after normalization. In the expansion, each squarefree product comes from O_h(1) ordered tuples, and centering multiplies these bounds by at most O_h((log log X)^h). Subtracting counts at X/2 gives the stated dyadic box. The Bernoulli mean and variance are both log log X+O_h(1), and their normalized moments are Gaussian (in the moment expansion, only pairings survive at leading order). This is the standard [small-prime moment mechanism for shifted primes](https://dms.umontreal.ca/~andrew/PDF/ErdosKac.pdf#page=9). Thus omega(x) has the stated Gaussian normalization. The same first and second moments restricted to l≡2 mod 3 give mean (1/2) log log X+O(1), variance O(log log X); hence B=1 on a density-zero set.

Finally Omega(x)−omega(x) is bounded in probability. For l≤X^(1/10), l^j≤X^(1/5), j≥2 and l not dividing 3M, its expected contribution is bounded by the convergent sum of 1/phi(l^j), again by Bombieri–Vinogradov over distinct power moduli. For higher powers of these small l, the count over *all integers* in the required progression is O(X^(9/10) log X+X^(1/10) log X), since there are at most X^(1/10) log X candidate powers, each greater than X^(1/5). The finitely many l dividing 3M have bounded expected contribution by the same argument: if v_l(p+3) exceeds the fixed part of M, the compatible modulus grows as l^j; otherwise the contribution is bounded by that fixed part. Larger primes contribute at most 10 to Omega. Since 3^omega≤tau(x²)≤3^Omega, the logarithms differ from (log 3)·omega(x) by a quantity bounded in probability. Together with the exact formula on B≥3 this proves the Gaussian law.

## Replay

```js
const examples=[{"p":3476761,"q":11,"x":869193,"fs":[[3,2],[13,1],[17,1],[19,1],[23,1]],"b":{"T":27,"core":[2,0,0,1,0]},"op":21,"tr":39},{"p":18779881,"q":23,"x":4694976,"fs":[[2,6],[3,3],[11,1],[13,1],[19,1]],"b":{"T":63,"core":[5,0,0,0,1]},"op":49,"tr":97},{"p":25141201,"q":47,"x":6285312,"fs":[[2,11],[3,2],[11,1],[31,1]],"b":{"T":15,"core":[11,0,0,1]},"op":10,"tr":20}];
function check({p,q,x,fs,b,op,tr}){
 const R=(q-1)/2,prime=n=>{if(n<2)return false;for(let i=2;i*i<=n;i++)if(n%i===0)return false;return true;};
 if(!prime(p)||!prime(q)||!prime(R)||p%840!==1||4*x-p!==q||
    fs.reduce((s,[l,e])=>s*l**e,1)!==x||!fs.every(([l])=>prime(l)))throw Error("parameters");
 const sq=new Set(Array.from({length:R},(_,i)=>(i+1)**2%q)),A=fs.map(([l])=>l%q===1?0:sq.has(l%q)?2:1);
 const W=b.core.reduce((s,a,i)=>s+a*A[i],0),T=fs.reduce((s,[l,e],i)=>s*Math.floor((2*e+1)/(2*b.core[i]+1)),1);
 if(W<R||T!==b.T||!b.core.some((a,i)=>a&&A[i]===1&&fs[i][0]%q!==q-1))throw Error("core");
 const P=BigInt(p),Q=BigInt(q),X=BigInt(x),U=[1n];
 for(const[l,e]of fs){
   const old=U.slice();let v=1n;
   for(let j=1;j<=2*e;j++){v*=BigInt(l);for(const u of old)U.push(u*v);}
 }
 const sets=[new Set(),new Set()];
 for(let j=0;j<2;j++)for(const u of U){
   const a=P**BigInt(j)*u,b=(P*X)**2n/a;
   if((a+P*X)%Q||(b+P*X)%Q)continue;
   let y=(a+P*X)/Q,z=(b+P*X)/Q;
   if(4n*X*y*z!==P*(X*y+X*z+y*z))throw Error("identity");
   sets[j].add(y<z?[y,z].join():[z,y].join());
 }
 if(sets[0].size!==tr||sets[1].size!==op||[...sets[0]].some(v=>sets[1].has(v)))throw Error("counts");
 return [p,W,T,T+Math.ceil(T/2),op,tr];
}

function test3(p){
 const P=BigInt(p),x=(p+3)/4,X=BigInt(x),fs=[];let t=x;
 for(let l=2;l*l<=t;l++)if(t%l===0){let e=0;while(t%l===0){t/=l;e++;}fs.push([l,e]);}
 if(t>1)fs.push([t,1]);
 let T=1,B=1;for(const[l,e]of fs){if(l%3===1)T*=2*e+1;else B*=2*e+1;}
 const want=T*(3*B-2-(p%3===1?1:-1))/4,U=[1n];
 for(const[l,e]of fs){const old=U.slice();let v=1n;for(let j=1;j<=2*e;j++){v*=BigInt(l);for(const u of old)U.push(u*v);}}
 const S=new Set();
 for(const j of [0n,1n])for(const u of U){
   const a=P**j*u,b=(P*X)**2n/a;
   if((a+P*X)%3n||(b+P*X)%3n)continue;
   const y=(a+P*X)/3n,z=(b+P*X)/3n;
   if(4n*X*y*z!==P*(X*y+X*z+y*z))throw Error(p);
   S.add(y<z?[y,z].join():[z,y].join());
 }
 if(S.size!==want)throw Error([p,S.size,want]);
}
const prim=n=>{for(let d=2;d*d<=n;d++)if(n%d===0)return false;return n>1;};
let n=0;for(let p=5;p<10000;p+=4)if(prim(p)){test3(p);n++;}
console.log(n,examples.map(check));
```
