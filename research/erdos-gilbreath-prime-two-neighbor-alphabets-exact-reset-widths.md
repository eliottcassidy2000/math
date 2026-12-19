# Exact prime synchronization widths for the neighboring gap alphabets 4/6 and 6/8

For actual consecutive primes all above 5, suppose the full gaps come only from {4,6} or only from {6,8}. Read the new-only moving edge and **put an arbitrary old-dependent strip under cap H immediately after the first gap**. For either alphabet, the largest width that a literal prime word can universally cool (and hence synchronize within each parity class) is

| Reset cap H | 2 | 3 | 4 | ≥5 |
|---|---:|---:|---:|---:|
| Largest width | 3 | 2 | 1 | 0 |

This is an exact finite-alphabet result about actual prime continuations, not a comparison at an uncontrolled incoming first gap or a proof of Gilbreath. It extends the [2/4 alternation obstruction](https://github.com/eliottcassidy2000/math/blob/d42238e89109ff2b1edfe54ec48a8375d0f0ac18/research/gilbreath-fixed-two-gap-minimum-and-prime-alternation-barrier.md) to the next two alphabets.

## Stationary rail plus one marked address

More generally for consecutive half-gap values A,A+1 and primes above 3, if A≡1 mod 3 the two steps are opposite nonzero residue steps. They must alternate, so the moving boundary is zero from time 3. Otherwise one symbol s is divisible by 3 and the other d differs by 1. The latter moves the prime from one nonzero residue mod 3 to the other, with a fixed sign; it can appear at most once, even after many s steps. A nonconstant word therefore has the form s^a d s^b. For t≥2 the moving boundary is binary with a pulse exactly when
```
a is a binary submask of t−1, equivalently binom(t−1,a) is odd.
```
Encode d as a single 1 in the top row. The absolute first differences are exactly the XOR first differences of this indicator, since |d−s|=1. All later rows stay binary and Pascal gives the pulse addresses. A constant word has no pulses from time 2. The address is essential, just as in the [delayed one-kink pulse clock](https://github.com/eliottcassidy2000/abstract-structures/blob/023128cdec3bfc9593c64aac50a5188945a35983/abstract-concepts/gilbreath-admissible-dyadic-pulse-clock-one-kink.md).

For a more general wheel check at an odd prime ell not dividing s, normalize offsets by the stationary step 2s. They are the two consecutive intervals of residues [0,a] and [a+u,a+u+b], where u=d/s mod ell. In particular a,b≤ell−2, and the maximum b for a given a is
```
u=0: ell-a-2
u=1: ell-a-3
u>=2, a<=ell-u: ell-2
u>=2, a>ell-u: 2ell-a-u-2.
```
A negative value means no such word. Indeed a missing residue must be a+q with 1≤q≤ell−a−1. Its forward distance from a+u around the circle is (q−u) mod ell. Maximize this distance, and subtract one. This is a local upper test, not generally sufficient for literal prime realization.

## Exact witnesses and upper check

For s=3, take ell=5 and check the at most sixteen pairs 0≤a,b≤3 for each d. The latest pulse is at absolute step 4 in either alphabet, so by the [sharp first eligible pulse rule](https://github.com/eliottcassidy2000/abstract-structures/blob/264f349a9ef887acbadad459ee9d20f0943c1052/abstract-concepts/gilbreath-moving-sparse-first-eligible-pulse-sharp.md) even cap two cannot universally cool width 4 from the time-1 reset. Also no wheel-surviving word has more than three pulses, so even width one fails for H≥5. The only additional upper test needed is width 3 at cap 3 and width 2 at cap 4; exhaustive replay of their 64 and 25 entrance states, respectively, rejects every wheel-surviving word. Cooling is necessary for universal parity merging here because the initial binary representative of each parity stays binary throughout the time-1 reset experiment.

For {4,6}, the consecutive primes 12637,12641,12647,12653,12659 give the reset boundary **111**, attaining width 3 at cap 2 and width 1 at cap 4. The consecutive primes 14731,14737,14741,14747,14753,14759 give **1010**, attaining width 2 at cap 3. This last zero matters: a follower can still be fed by the old strip when the external pulse is zero. For {6,8}, the corresponding witnesses start at 1733 and 83417.

```js
function cool(bits,n,H){
 for(let seed=0;seed<(H+1)**n;seed++){
  let z=seed,x=Array.from({length:n},()=>{const a=z%(H+1);z=(z-a)/(H+1);return a;});
  for(let q of bits)x=x.map(u=>q=Math.abs(q-u));
  if(x.some(u=>u>1))return false;
 }
 return true;
}
for(const d of [2,4]){
 const words=[];
 for(let a=0;a<=3;a++)for(let b=0;b<=3;b++){
  let r=0;const residues=new Set([0]);
  for(const h of [...Array(a).fill(3),d,...Array(b).fill(3)])residues.add(r=(r+2*h)%5);
  if(residues.size===5)continue;
  const bits=Array.from({length:a+b},(_,j)=>+( ((j+1)&a)===a ));
  if(bits.slice(3).some(Boolean)||bits.reduce((s,x)=>s+x,0)>3)throw Error('late pulse');
  words.push(bits);
 }
 for(const [H,n] of [[2,3],[3,2],[4,1]]){
  if(words.some(bits=>cool(bits,n+1,H))||!words.some(bits=>cool(bits,n,H)))throw Error('width');
 }
}
function prime(p){for(let j=2;j*j<=p;j++)if(p%j===0)return false;return p>1;}
for(const [p,gaps] of [[12637,[4,6,6,6]],[14731,[6,4,6,6,6]],
                       [1733,[8,6,6,6]],[83417,[6,8,6,6,6]]]){
 let q=p;if(!prime(q))throw Error('start');
 for(const g of gaps){for(let j=1;j<g;j++)if(prime(q+j))throw Error('interloper');q+=g;if(!prime(q))throw Error('end');}
}
if(!cool([1,1,1],3,2)||!cool([1,0,1,0],2,3)||!cool([1,1,1],1,4))throw Error('witness');
```
