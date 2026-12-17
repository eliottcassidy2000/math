# The full separation frontier for two split cross-hole guards

Take the [span-176 pair and its four cross-required holes](https://github.com/eliottcassidy2000/math/blob/8465591f9c259a983f3f0b3314d8be7e264810ba/research/heraclitus-gilbreath-shared-wheel-cross-holes-guard-size-tradeoff.md). Preserve a common starting wheel through 19, so the separation is m·9,699,690, m a positive integer. Outside that wheel allow **two new guard primes**, and charge the larger one. Here is the complete Pareto frontier (guard cap, smallest m at a strict improvement):

| Order | Complete frontier |
|---|---|
| A then B | (31,398), (47,186), (53,147), (59,137), (61,48), (67,24), (107,6), (761,1) |
| B then A | (31,67), (47,2), (538871,1) |
| Either order | **(31,67), (47,2), (761,1)** |

Thus two primes of size at most 31 already suffice if separation can grow: put B first and separate by 649,879,230. With cap 47, halve the original large-prime problem differently: use B first at separation 19,399,380. To get the original minimum separation, switch to A-first and pay 761. This is the cost for the four cross-holes only. It does not force the other unwanted sites composite or make the desired sites prime.

## Why there are only two matching patterns

In A the cross-holes are 80 and 84; in B they are 26 and 96. No new prime p>19 divides the in-window differences 4 or 70. A two-prime cover must therefore pair each A hole with a different B hole, one on each prime. With A first, pairing local holes h and k at p requires
```
 m·9,699,690 ≡ h−k (mod p).
```
In that class the physical guard is the start residue −h mod p. It misses all wanted sites in the two shifted windows **if and only if** h is an allowed guard residue relative to A and k is an allowed guard residue relative to B separately. This decouples the mask legality from the unknown distance. For each matching and each pair of distinct usable primes, CRT gives one class of m modulo their product. Take its least positive element. For instance, B-first at cap 31 pairs B's 26 with A's 84 at prime 31, and B's 96 with A's 80 at prime 23. At cap 47 the two guards are 47 and 43 with the same pairing.

## Proof of exhaustiveness

Enumerate distinct primes through 107 in the two matchings; the exact replay below gives the low-cap rows. At that point A-first already has m=6, so any further improvement has m in 1,…,5. For each such fixed m every admissible pairing prime divides one of the two explicit physical differences. Factoring those differences gives the minimum caps 761, 262153, 8599, 3233231, 2694359 respect­ively. Only the first can improve the frontier before or at cap 761, which already reaches m=1. Likewise B-first has m=2 at cap 47, and factoring m=1 gives exactly 538871. This uses no numerical separation cap or guess about large primes.

Atlas inputs: [cyclic two-rail resources](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-two-rail-page-resources-and-same-order-clones.md) distinguish oriented resources; [cyclic wheel private holes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-wheel-span-and-private-holes.md) tell which holes belong to the marked window; and [CRT guard packets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/dickson-consecutive-prime-packet-crt-guards.md) explain why covering holes leaves the prime-tuple assertion separate. At p≤19 the original common wheel is preserved; at any larger prime the 22 required sites cannot fill every class. The two guard primes add named congruences, not a prime count.

```js
const A=[0,2,6,14,26,92,96,104,170,174,176],B=[0,2,6,14,80,84,92,104,170,174,176],H=[80,84],K=[26,96],M=9699690;
const allow=(A,x,p)=>A.every(a=>(a-x)%p!==0);
function fac(n){n=Math.abs(n);let Z=[];for(let p=2;p*p<=n;p++)if(n%p===0){Z.push(p);while(n%p===0)n/=p;}if(n>1)Z.push(n);return Z;}
function fixed(a,b,h,k,m){
 let out=[];for(const [i,j] of [[0,1],[1,0]])for(const p of fac(M*m+k[i]-h[0]))for(const q of fac(M*m+k[j]-h[1])){
  if(p===q||p<=19||q<=19||!allow(a,h[0],p)||!allow(b,k[i],p)||!allow(a,h[1],q)||!allow(b,k[j],q))continue;
  out.push([Math.max(p,q),p,q,i]);}
 return out.sort((a,b)=>a[0]-b[0])[0]??null;
}function frontier(a,b,h,k){
 const P=Array.from({length:85},(_,i)=>i+23).filter(p=>fac(p)[0]===p);
 function mod(x,p){return (x%p+p)%p;}
 function inv(x,p){for(let j=1;j<p;j++)if(x*j%p===1)return j;throw Error("CRT");}
 const out=[];
 for(const [i,j] of [[0,1],[1,0]])for(const p of P)for(const q of P)
  if(p!==q&&allow(a,h[0],p)&&allow(b,k[i],p)&&allow(a,h[1],q)&&allow(b,k[j],q)){
   const r=mod((h[0]-k[i])*inv(M%p,p),p),s=mod((h[1]-k[j])*inv(M%q,q),q);
   let c=r+p*mod((s-r)*inv(p%q,q),q);
   out.push([Math.max(p,q),c||p*q,p,q,i]);
  }
 out.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
 let best=Infinity;
 return out.filter(r=>r[1]<best&&(best=r[1])>0);
}
const ap=frontier(A,B,H,K),bp=frontier(B,A,K,H);
if(JSON.stringify(ap.map(r=>r.slice(0,2)))!=="[[31,398],[47,186],[53,147],[59,137],[61,48],[67,24],[107,6]]"||
 JSON.stringify(bp.map(r=>r.slice(0,2)))!=="[[31,67],[47,2]]")throw Error("low caps");
const early=Array.from({length:5},(_,i)=>fixed(A,B,H,K,i+1)?.[0]);
if(String(early)!=="761,262153,8599,3233231,2694359"||fixed(B,A,K,H,1)?.[0]!==538871)throw Error("early separations");
```
