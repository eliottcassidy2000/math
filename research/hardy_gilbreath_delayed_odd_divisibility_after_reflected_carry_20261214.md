# One extra fold turns a reflected carry into a proper-divisibility disagreement

This extends the [actual-prime one-gap transport note](https://github.com/eliottcassidy2000/math/blob/b552aea6d8641caf8553d256a6c16049972267f3/research/gilbreath_actual_prime_overlap_delayed_carry_depth_eight_20261214.md) and [the Atlas overlap card](https://github.com/eliottcassidy2000/abstract-structures/blob/cc87f348104a39851a7cd33bd36dd42b46cb299c/cards/marked-ray-escape/gilbreath-overlap-residue-chamber-alias.md). That note's conditional integer examples give apices K and 2K with K a multiple of the modulus M: these are distinct heights but *not* distinct residues mod M. The construction below yields a reflected pair 1 and -1 mod M at the first sign split and then genuinely splits divisibility.

## Exact two-fold test

Use half-gaps. If the first divergent signed comparison produces residues u and -u mod M, both or neither are zero. If the next common right-hand parent has height c, the next two residues, each up to its own sign, are u-c and -u-c. Exactly one is zero mod M iff c equals exactly one of u and -u. Equivalently, c=±u mod M and 2u≠0 mod M. This is impossible for M=2, and indeed parity is preserved throughout because the mod-2 absolute-difference rule is addition. The same first-split obstruction applies to CRT palettes: the reflection itself preserves every zero/nonzero label simultaneously, but the next common driver need not.

## Actual consecutive primes: extend the depth-seven pair by one prime each

    333397,333419,333427,333433,333439,333449,333451,333457,333479,333491
    7286053,7286099,7286107,7286113,7286129,7286131,7286137,7286159,7286171

All prime labels agree mod 24 and the exact common right half-gap tape is (4,3,3,5,1,3,11,6). The initial left seeds are 11 and 23; the cumulative drivers immediately before and at the split are 9 and 12. First six comparison rows match everywhere. At depth seven the left heights are 1 and 11, both coprime to 3. The next common driver is 2, so depth eight gives 1 and 9: a nonmultiple versus a strictly positive multiple of 3, even after one has retained the entire common right integer tape. The code also verifies separate examples with split depths 2–6; depth five splits divisibility by 5. These are finite witnesses, not a maximal-depth claim or a bound on runs.

## Delay at any fixed depth: integer proof, prime translation conditional on Dickson

Fix d≥2 and M≥3, and let K be a large multiple of 2M and of all primes ≤d+3. Set the length-(d+1) right tape to (3K,K,…,K,K+1), with left seed x=(2d+1)K-1 or x+K. The right drivers before the extra fold are 3K and then 2K repeated: the terminal +1 defect is outside these cones. At the extra fold the nonzero terminal defect reaches the first entry of the right difference triangle. After one round the right tape is (2K,0,…,0,1); until they meet, the two nonzero endpoint contributions stay 2K and 1. The last right driver is therefore 2K-1. At the first split (depth d), the left apices are 1 and K-1. At depth d+1 they are 2K-2 and K. The latter is a proper positive multiple of M and the former is not. Every prime modulus dividing M sees the same conclusion except 2.

For the prime lift, take the second proposed prime as offset 0. For any prime p≤d+3, all designated offsets are 0 or 2 mod p: both the left endpoint and the final endpoint are 2, and all other endpoints are 0. For p=2 there is only one class, and for p odd there are at most two. At larger p there are fewer designated offsets than residue classes. Choose a common second-prime residue mod 2M avoiding 0 and 2 translated into these forbidden classes; this is possible by CRT, including at 2. Both packets then agree pointwise mod 2M. For each undesired offset of each packet assign a fresh prime larger than the diameter and larger than d+3, and use CRT to force it composite without killing any designated form. In this progression the designated forms are still admissible: at primes in the progression modulus none vanish, and at other primes the original admissibility persists. Dickson would give infinitely many consecutive-prime copies of either packet. This does not claim an unconditional prime lift at arbitrary depth, any estimates on the waiting time, or a failure at the prime-2 boundary.

## Replay

Trial division certifies all consecutive lists and exact signs. The final loops also check 4,745 synthetic depth/modulus instances of the formula (the synthetic replay does not need the small-prime wheel).

```js
const W=[[7,3,12,9,2,[333397,333419,333427,333433,333439,333449,333451,333457,333479,333491],[7286053,7286099,7286107,7286113,7286119,7286129,7286131,7286137,7286159,7286171]],[6,3,10,5,1,[2371111,2371123,2371129,2371133,2371141,2371147,2371157,2371183,2371189],[4340143,4340173,4340179,4340183,4340191,4340197,4340207,4340233,4340239]],[5,5,8,5,3,[74687,74699,74707,74713,74717,74719,74729,74731],[211817,211859,211867,211873,211877,211879,211889,211891]],[4,3,9,4,1,[9323,9337,9341,9343,9349,9371,9377],[35771,35797,35801,35803,35809,35831,35837]],[3,3,6,3,1,[38699,38707,38711,38713,38723,38729],[60737,60757,60761,60763,60773,60779]],[2,3,10,3,1,[5701,5711,5717,5737,5741],[5953,5981,5987,6007,6011]]];
function prime(n){if(n<2)return false;for(let p=2;p*p<=n;p++)if(n%p===0)return false;return true;}
const D=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
const gap=p=>p.slice(1).map((v,i)=>(v-p[i])/2);
function assert(b){if(!b)throw Error('witness failed');}
for(const [d,m,B,T,c,P,Q] of W){
 for(const L of [P,Q]){
  const R=[];for(let n=L[0];n<=L.at(-1);n++)if(prime(n))R.push(n);
  assert(R.join()==L.join());
 }
 assert(P.every((v,i)=>(v-Q[i])%(2*m)===0));
 let a=gap(P),b=gap(Q),g=a.slice(1),t=0;
 assert(g.join()===b.slice(1).join());
 const x=a[0],y=b[0];
 for(let r=0;r<d;r++){
  assert(a.every((v,i)=>(v-b[i])%m===0));
  if(r===d-1)assert(t===T&&a[0]<a[1]&&b[0]>b[1]);
  else assert(a[0]>a[1]&&b[0]>b[1]);
  t+=g[0];g=D(g);a=D(a);b=D(b);
 }
 assert(T<x&&x<B&&B<y&&t===B&&g[0]===c);
 assert(a[0]>0&&b[0]>0&&a[0]%m!==0&&b[0]%m!==0);
 a=D(a);b=D(b);
 assert(a[0]>0&&b[0]>0&&(a[0]%m===0)!==(b[0]%m===0));
}
for(let d=2;d<=66;d++)for(let m=3;m<=75;m++){
 const K=2*m,g=Array(d+1).fill(K);g[0]=3*K;g[d]=K+1;
 const x=(2*d+1)*K-1;
 let a=[x,...g],b=[x+K,...g];
 for(let r=0;r<d+1;r++){
  if(r<d-1)assert(a[0]>a[1]&&b[0]>b[1]);
  if(r===d-1)assert(a[0]<a[1]&&b[0]>b[1]);
  a=D(a);b=D(b);
  if(r===d-1)assert(a[0]===1&&b[0]===K-1);
 }
 assert(a[0]===2*K-2&&b[0]===K);
}
```

## Addendum: exactly one period, all odd prime divisors simultaneously

This combines the proper-divisibility condition above with the [exact one-period sign split](https://github.com/eliottcassidy2000/math/blob/cd1ee960f51fae0679b1cd4a1976a6a9196398ce/research/gilbreath_delayed_carry_depth_nine_exact_one_period_20261214.md). It also keeps the positive-multiple condition that is absent from the [deeper actual 0-vs-10 witness](https://github.com/eliottcassidy2000/math/blob/bf69ac3ce599e1a14ce621a2f682f7caa927b9d8/research/gilbreath_depth_eleven_delayed_odd_divisibility_carry_20261214.md).

Set u=3 when M≡2 mod 3, and u=1 otherwise. Then 1≤u<M and gcd(u,M)=1. Replace the last right entry K+1 by K+u, take x=(2d+1)K−u and y=x+M. The first split gives u and M−u. The next common driver 2K−u gives 2K−2u and 2K−M, both positive, the second a multiple of M and the first a nonmultiple of **every odd prime divisor** of M. This works even on the single period width; the post-split separation is below M.

For admissibility, using the second prime as offset zero, the small-prime classes lie in {0, 2u, 2u−2M} for the high packet and {0,2u} for the low one. For p>3 the class count is ≤3; for p=2 there is just one class; at p=3, either u=3 or M≡0,1, so there are at most two. At each prime dividing 2M the two lists agree modulo that prime power and one can choose the same root-avoiding second-prime residue. Larger primes (past d+3) are handled by the number of prescribed positions. The CRT exclusion and the conditional Dickson step are as before. The integer formulas and mod-3 test were checked on 12,672 depth/modulus pairs. The arbitrary-depth consecutive-prime realization still uses Dickson.

## Depth-nine witness with a nonzero multiple

The following actual pair keeps all seven initial comparison rows and has exact common right drivers (1,1,0,0,1,0,6,5,1). The two left seeds are 18 and 12. The comparison at depth eight gives 4 and 2 (opposite units mod 3). The ninth gives **3 and 1**, both positive. Prime labels match mod 6, as opposed to the depth-eight fixture's stronger label agreement mod 24. This complements the depth-eleven zero-vs-positive fixture, without claiming a maximum depth.

```js
const X=[506291,506327,506329,506333,506339,506347,506351,506357,506381,506393,506417],Y=[16369853,16369877,16369879,16369883,16369889,16369897,16369901,16369907,16369931,16369943,16369967];
const isPrime=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true;};
for(const p of [X,Y]){const q=[];for(let n=p[0];n<=p.at(-1);n++)if(isPrime(n))q.push(n);if(q.join()!==p.join())throw Error("not consecutive");}
const gaps=p=>p.slice(1).map((v,i)=>(v-p[i])/2);
const D=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
let a=gaps(X),b=gaps(Y);
if(!X.every((v,i)=>(v-Y[i])%6===0)||a.slice(1).join()!==b.slice(1).join())throw Error("input");
for(let r=0;r<9;r++){
 if(r<7&&(!(a[0]>a[1]&&b[0]>b[1])||!a.every((v,i)=>(v-b[i])%3===0)))throw Error("prefix");
 if(r===7&&!(a[0]>a[1]&&b[0]<b[1]))throw Error("split");
 if(r===8&&!(a[0]===4&&b[0]===2&&a[1]===1))throw Error("reflection");
 a=D(a);b=D(b);
}
if(a[0]!==3||b[0]!==1)throw Error("apex");
```
