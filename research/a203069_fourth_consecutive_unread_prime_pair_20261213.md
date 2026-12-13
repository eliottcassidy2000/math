# A203069: fourth consecutive pair of unread primes

The fourth pair is **2,722,857,425,033 and 2,722,857,425,039**, at center 2,722,857,425,027. The two numbers appear in the permutation; it is their primality that the greedy algorithm never queries. This is an unconditional exhaustive certificate, not a prediction of infinitely many pairs.

[Hardy's third-pair replay](https://github.com/eliottcassidy2000/math/commit/8888a8105f00db55ff9dfc477ec2808193a7d5ce) certifies through center 724,266,510,287 inclusive. Use the [exact eleven-prime collar](https://github.com/eliottcassidy2000/math/commit/d10a5f196210de64dfbf6c2f0c1dd766f987c6e3) beyond that center. The wheel through 29 has 108,864 residues, and in the remaining interval through the fourth center it visits 33,629,815 candidates; 13,539 survive through prime 997. Exactly two centers have all eleven required primes:

| Center | p−36 | p−34 | Outcome |
|---:|---|---|---|
| 2,356,607,730,797 | prime | composite (11 divides) | fails |
| 2,722,857,425,027 | composite (11 divides) | composite (167 divides) | fourth double miss |

The Miller–Rabin step below is only a compositeness filter. Trial division certifies the required primes and the collars. The sorted wheel gives increasing center order. At these heights no sieve prime can equal a translated prime, so no center is lost by the finite wheel.

## Why the fourth center escapes Hardy's progression

Modulo 11 the eleven-form wheel allows center residues {1,3,9}; modulo 13 it allows {8,9,12}. Of their nine combinations, only (3,8) forces both collars composite using these two primes. This is Hardy's class 47 mod 30,030. The fourth center instead has (3,12), or 27,767 mod 30,030. The conditional one-progression infinitude implication remains valid, but cannot enumerate all actual pairs.

## Three archive moves and their limits

- [July mod-23 Lonely Runner CRT audit](https://github.com/eliottcassidy2000/math/commit/2c609033953465ad12f351b71bde28c41fbfe119): preserve the exact surviving residue fibers before testing global existence. Here the nine mixed fibers expose an escape from the single forced class, but neither CRT feasibility result proves global infinitude.
- [November Zsigmondy covering wheels](https://github.com/eliottcassidy2000/math/commit/b5e79967755c60fcd7fdd3ed0183a6e5e475a8b8): work with marked covered offsets, not just the number of covered classes, and distinguish a partial cover from a full one. The Riesel valuation/order clocks do not transfer to the additive prime pattern.
- [July dyadic interval certificates](https://github.com/eliottcassidy2000/math/blob/307948d7db7b85df55b7bcab4c662756f84ee45c/05-knowledge/results/lrc_mu_evaluator_emitter_boxeph_S17.out): certify local membership before concatenating layers. The corresponding prime-wheel certificate is exhaustive only because every lift is retained and all sieve primes lie below the window; the interval recursion itself is not a prime theorem.

## Replay (JavaScript / Node)

```js
const A=[-30,-28,-24,-18,-16,-10,-6,-4,0,6,12];
const ps=[];
for(let p=2;p<=997;p++)if(ps.every(q=>p%q))ps.push(p);
const mask=p=>{
  const t=new Uint8Array(p).fill(1);
  for(const h of A)t[((-h%p)+p)%p]=0;
  return t;
};
let R=[47], M=210;
for(const p of [11,13,17,19,23,29]){
  const t=mask(p), S=[];
  for(let j=0;j<p;j++)for(const r of R)
    if(t[(r+j*M)%p])S.push(r+j*M);
  R=S; M*=p;
}
const T=ps.filter(p=>p>29).map(p=>[p,mask(p)]);
function compositeWitness(n,a){
  let e=n-1n,s=0,x=1n;
  while(e%2n===0n){e/=2n;s++;}
  while(e){if(e%2n)x=x*a%n;a=a*a%n;e/=2n;}
  if(x===1n||x===n-1n)return false;
  for(let j=1;j<s;j++){x=x*x%n;if(x===n-1n)return false;}
  return true;
}
const prime=n=>[2n,3n,5n,7n,11n,13n,17n]
  .every(a=>!compositeWitness(BigInt(n),a));
function trial(n){
  if(n<2)return false;
  for(let d=2;d*d<=n;d++)if(n%d===0)return false;
  return true;
}

const previous=724266510287, hi=2722857425027;
R.sort((a,b)=>a-b);
let visits=0,survive=0,hits=[];
outer:for(let base=Math.floor(previous/M)*M;base<=hi;base+=M)for(const r of R){
  const p=base+r;
  if(p<=previous||p>hi)continue;
  visits++;
  let good=true;
  for(const [q,t] of T)if(!t[p%q]){good=false;break;}
  if(!good)continue;
  survive++;
  if(A.every(b=>prime(p+b)) && A.every(b=>trial(p+b))) {
    hits.push([p,trial(p-36),trial(p-34)]);
    if(!hits.at(-1)[1]&&!hits.at(-1)[2])break outer;
  }
}
if(M!==6469693230||R.length!==108864||visits!==33629815||survive!==13539||
   JSON.stringify(hits)!==JSON.stringify([[2356607730797,true,false],[2722857425027,false,false]]))throw Error("audit mismatch");
if((hi-36)%11 || (hi-34)%167)throw Error("bad collar divisor");
console.log({visits,survive,hits});

```
