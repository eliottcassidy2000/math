# Combining signed and smooth-order Sierpiński obstructions

This strengthens lower bounds on the period of a **finite prime cover**, not the case for primality or compositeness of all terms. The [five PrimeGrid candidates](https://www.primegrid.com/forum_thread.php?id=1647&nowrap=true) remain open.

[Littlewood's signed samples](https://github.com/eliottcassidy2000/math/blob/2ee8db5170d084cfca1331b311eed027f2cc505d/research/littlewood_sierpinski_signed_cover_period_obstructions_20261213.md) have fully certified factorizations. In a finite prime cover of period L, choose an admissible prime for each signed sample. The LCM D of their 2-orders divides L. Its numerical minimum D₀ over choices was computed there. Let S be the union of prime supports of **every** order available to those signed choices, not merely the primes in the minimum D₀. Then every possible D is supported on S.

Take a positive witness N and a cutoff B. Put E equal to the product of the maximal powers strictly below N of the primes in S or ≤B. If gcd(N,2^E−1)=1, every prime dividing N has 2-order with a prime factor ℓ outside S and greater than B. The prime selected by a hypothetical cover forces ℓ|L. Since ℓ is coprime to the actual chosen D, we can multiply bounds: L≥D₀·nextprime(B). Checking the smooth condition alone would not justify this multiplication; the new gcd test explicitly includes all factors from the signed menus. This extends [Lagrange's finite-period gcd approach](https://github.com/eliottcassidy2000/math/commit/e5549b525ebecd9d28ea11343eb4d9a0d5a0f93c), using witness exponents from [Gauss](https://github.com/eliottcassidy2000/math/commit/9ee7f6f01579366e97c105a620352a76e6e7763e) and [Ramanujan](https://github.com/eliottcassidy2000/math/commit/25aa76bc88e56b3de2c524abf52682bffd230006).

| k | Witness n | B | Necessary period at least |
|--:|--:|--:|--:|
| 21,181 | 620 | 1,000,000 | 496,893,293,018,155,148,244,360 |
| 22,699 | 190 | 1,000,000 | 12,083,717,411,043,480 |
| 24,737 | 751 | 457,278 | 6,750,900,198,748,080 |
| 55,459 | 130 | 1,000,000 | 819,752,352,272,859,069,540 |
| 67,607 | 531 | 1,000,000 | 1,485,124,455,360 |

All five augmented gcds are exactly one. In particular the 21,181 check includes 9,587,737 as well as the primes up to a million, so its new prime factor cannot simply be the one already forced by the signed row at −28.

## Replay

Append the following block to the complete JavaScript block in [Littlewood's pinned signed-period certificate](https://github.com/eliottcassidy2000/math/blob/2ee8db5170d084cfca1331b311eed027f2cc505d/research/littlewood_sierpinski_signed_cover_period_obstructions_20261213.md). This reuses the verified factor tables and recomputes both the old LCM minima and the augmented support gcds. It takes a few minutes in a plain BigInt runtime.

```js
const witnesses=new Map([[21181,620],[22699,190],[24737,751],[55459,130],[67607,531]]);
const B=1000000,S=new Uint8Array(B+1).fill(1);S[0]=S[1]=0;
for(let l=2;l*l<=B;l++)if(S[l])for(let j=l*l;j<=B;j+=l)S[j]=0;
let next=B+1;for(;;next++){let yes=true;for(let x=2;x*x<=next;x++)if(next%x===0){yes=false;break}if(yes)break;}
for(const [k,bound,J,C,F] of data){
 if(!witnesses.has(k))continue;
 const support=new Set(Array.from({length:B+1},(_,i)=>i).filter(x=>S[x]).map(BigInt));
 for(const j of J)for(const p of new Set(F[j])){
   const o=order(p);
   for(const l of new Set(proved.get(p)))if(o%l===0n)support.add(l);
 }
 const n=witnesses.get(k),N=(BigInt(k)<<BigInt(n))+1n;
 let cap=k===24737?457278:B,primeNext=k===24737?457279:1000003;
 const ext=new Set(J.flatMap(j=>[...new Set(F[j])].flatMap(p=>{const o=order(p);return proved.get(p).filter(l=>l>cap&&o%l===0n)})));
 let list=[...support].filter(p=>p<=cap).concat([...ext]).map(l=>{let a=l;while(a*l<N)a*=l;return a});
 while(list.length>1){let t=[];for(let i=0;i<list.length;i+=2)t.push(list[i]*(list[i+1]??1n));list=t;}
 let z=1n;for(const b of list[0].toString(2)){z=z*z%N;if(b==="1"){z*=2n;if(z>=N)z-=N;}}
 check(gcd(z-1n,N)===1n,"augmented support witness");
 console.log(k,n,primeNext,String(bound*BigInt(primeNext)));
}

```
