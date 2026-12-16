# The Gilbreath endpoint tail leaves just one large frontier prime

Sharpening the [primorial-tail window](https://github.com/eliottcassidy2000/math/blob/bc09b2df3218518a8d42b32067f974b3448d49ef/research/gilbreath-shift-packet-exact-primorial-tail-window.md): in the extended endpoint pattern (b_j+2ja), the first six (b_j) are (0,0,4,18,34,34) and the rest are 70. Write `M_L` for the product of odd primes through L−6. For L>706, all local tests pass exactly when (M_L divides a) and the following one-prime gate passes:

| L | Prime to test, if prime | Forbidden 2a mod p |
|---|---|---|
| even | L−5 | −14, −35/2, −22, −26, −36 |
| odd | L−4 | −35/2 |

Consequently one of the first six multiples of `M_L` always works, and for odd L one of the first two. For 707≤L≤100,000 the only L at which `M_L` itself fails is 16,572, with p=16,567. There (M_L≡−13 mod p): the one tail hole is (70−26·5=18−26·3), so head index 3 fills it. Doubling passes. The small values of the minimum shift are 15,30,30,105 at L=10,11,12,13.

## Proof

A prime p≤L−6 not dividing 2a sees a complete turn of the tail. If p divides 2a, the entire residue set lies in {0,4,18,34,70}, which never fills a prime (check 2,3,5). Primes greater than L are automatic. For an odd remaining p with p∤a put s=L−p (0≤s≤5) and t=2a. The missing tail residues are (70+tj) with j=s,…,5. An obstruction requires each missing residue to be hit by a head index h, i.e. ((j-h)t=b_h-70). Above p=700, each denominator is nonzero for a viable equation, and two ratios agree mod p iff their integer cross-difference vanishes: its absolute value is at most 700. The exact six-position test is:

```js
const b=[0,0,4,18,34,34]
for(let s=0;s<6;s++){
  const roots=[]
  for(let h=0;h<6;h++)if(h!==s){
    const u=b[h]-70,v=s-h
    if(Array.from({length:6-s},(_,i)=>s+i).every(j=>
        b.some((z,k)=>(j-k)*u===(z-70)*v)))roots.push(u/v)
  }
  console.log(s,roots)
}
// 0–3: []; 4: [-17.5]; 5: [-14,-17.5,-22,-26,-36]
```

Parity selects at most one prime. Its modulus is coprime to `M_L`, so the first six multipliers have distinct residues. The integer cross-difference test is what changes six potential prime positions into one.

## Finite replay

```js
const N=100000,prime=Array(N+1).fill(true)
prime[0]=prime[1]=false
for(let d=2;d*d<=N;d++)if(prime[d])
  for(let j=d*d;j<=N;j+=d)prime[j]=false
const b=[0,0,4,18,34,34],mod=(a,p)=>(a%p+p)%p
let M=1n,fail=[]
for(let L=7;L<=N;L++){
  if(L-6>2 && prime[L-6]) M*=BigInt(L-6)
  const G=[]
  for(let p=Math.max(3,L-5);p<=L;p++)if(prime[p])
    G.push([p,Number(M%BigInt(p))])
  const bad=k=>G.filter(([p,m])=>{
    const t=2*m*k%p
    if(!t)return false
    const head=b.map((z,h)=>mod(z+t*h,p))
    for(let j=L-p;j<6;j++)
      if(!head.includes(mod(70+t*j,p)))return false
    return true
  }).map(([p])=>p)
  const obs=bad(1)
  if(obs.length){
    let k=2; while(bad(k).length)k++
    fail.push([L,k,obs])
  }
}
console.log(fail.filter(([L])=>L>706)) // [[16572,2,[16567]]]
```

This is endpoint admissibility only. It does not find an eleven-prime packet. Like the [partial wheel](https://github.com/eliottcassidy2000/math/blob/956328f9089aa3fd299b26ad6e05690884e2e559/research/gilbreath-shift-fifteen-ten-prime-search-replay-and-shift-thirty.md), it keeps the names of the holes, not just their number. The [atlas's located-erasure test](https://github.com/eliottcassidy2000/abstract-structures/blob/cf58f716eded85fb3047b8cff60207e8f1581cb8/concepts/guarded-computation/located-erasure-and-adaptive-batch-opening.md), Moore seam matchings, and signed modular wedges are distinct settings where the location likewise matters.
