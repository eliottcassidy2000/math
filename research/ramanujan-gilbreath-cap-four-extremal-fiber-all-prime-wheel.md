# All-prime wheel survival of the largest cap-four boundary fiber

Let n=k−2 and start with the [largest cap-four boundary family](https://github.com/eliottcassidy2000/math/blob/91406342d9c4cf27837d5caabf2f0147dd1fb5c6/research/ramanujan-gilbreath-cap-four-exact-largest-boundary-fiber.md): endpoints 1, n interior symbols from {0,2,4}, and the first and last nonzero interior symbols are 2 (or the entire interior is zero). Translate every symbol by a common positive integer c and regard them as half-gaps. Let A_n count underlying words admitting at least one positive translate whose prime-site offsets are admissible at every prime. Then
```
A_n = (9/32)·2^n + O((9/5)^n).
```
The leading family consists of exactly 9·2^(n−5) words for n≥5; one width-dependent translation works for this entire family. Thus beyond the exponential thinning from 3 to 2 there is **no further exponential loss at any finite or full prime wheel** in this cap-four family. This contrasts with the [cap-five alternating family](https://github.com/eliottcassidy2000/abstract-structures/blob/43e9404e50ca04b7dff302190f9409a6e078d6f4/abstract-concepts/gilbreath-cap-five-boundary-fiber-mod-three-wheel.md), which already loses additional growth at the joint 3 and 5 wheel.

## The unique dominant translation modulo 15

Work in half-gap residue units. The cumulative residues must stay in S={1,2,4,7,8,11,13,14} mod 15. At shift c=13, the interior steps are −2,0,+2 and the end steps are −1. The interior graph consists of the three two-point components {1,14}, {2,4}, {11,13} and singletons {7},{8}. Only {1,14} allows both end steps, entering at 1 and exiting from 14. Inside it, interior symbol 2 is a loop; 0 runs from 1 to 14; 4 runs from 14 to 1. Therefore before the first 2 there are either zero or one symbols 0, and similarly after the last 2. Take these two lengths i,j∈{0,1}. For n≥5, the intervening unconstrained path has length n−i−j−2≥1 on the all-ones two-state matrix with specified ends, hence 2^(n−i−j−3) choices. Summing gives 9·2^(n−5), without double counting the words or their starts.

For every other c mod 15, ignore the endpoint restrictions and use the matrix on S with step set {c,c+2,c+4}. In at most 14 steps the maximum row sum of its j-th power is strictly less than (9/5)^j (below is an exact integer test). Thus all other shifts together contribute O((9/5)^n) words, even before enforcing any more prime wheels.

## Every dominant word passes all primes on a common positive translate

Choose the positive c=W−2 with W the product of all odd primes at most n+3 (or any positive multiple of that product, minus two). At each such prime p the entire word walks on two cumulative residues u,u−2 in the middle. The extra end residues are u+1 and u−3. Avoid u∈{0,2,−1,3} mod p. Such u exists: at 3 and 5 one can choose u=1, and any p≥7 has more than four residues. At 2 the actual gaps are even and all site offsets coincide. For primes larger than n+3 the n+3 sites cannot exhaust the residues anyway. This proves simultaneous admissibility for every word in the dominant class; the upper and lower bounds give the asserted asymptotic.

This is a genuinely positive-gap construction but not an unconditional prime occurrence. Under the prime-tuples conjecture each finite legal tape can be realized infinitely often with no extra intervening primes, by using fresh primes larger than the tape span to force each unmarked position composite on a progression before applying the conjecture. Neither that conditional realization nor the raw wheel estimate transfers this argument to deeper folds or proves Gilbreath’s leading-one claim. The [older fixed-width full-guard extension](https://github.com/eliottcassidy2000/math/blob/a8b3b3d6249b060aebc312915e49a942804c9083/research/ramanujan-gilbreath-width52-product-conditioned-apex-deadline.md) is a separate reminder that a preserved raw record need not suffice for the next marked output.

```js

const S=[1,2,4,7,8,11,13,14];
const step=(x,c,a)=>(x+c+a)%15;
const firstLastOK=A=>{const nz=A.filter(Boolean);return !nz.length||nz[0]===2&&nz.at(-1)===2;};
function count(n){
 let A=[],N=0,G=0;
 function f(i){if(i===n){
   if(!firstLastOK(A))return;
   function pass(c){return S.some(x=>[1,...A,1].every(a=>{x=step(x,c,a);return S.includes(x);}));}
   if(pass(13))N++;
   if(Array.from({length:15},(_,i)=>i).some(pass))G++;
   return;
 }for(const a of [0,2,4]){A.push(a);f(i+1);A.pop();}}
 f(0);return [n,N,G];
}
for(const c of Array.from({length:15},(_,i)=>i).filter(i=>i!==13)){
 const T=S.map(x=>[0,2,4].map(a=>S.indexOf(step(x,c,a))).filter(i=>i>=0));
 let v=S.map(()=>1n), ok=false;
 for(let j=1n;j<=14n;j++){
  v=T.map(r=>r.reduce((s,i)=>s+v[i],0n));
  if(v.every(u=>u*5n**j<9n**j)){ok=true;break;}
 }
 if(!ok)throw Error(c);
}
for(let n=5;n<=9;n++)if(count(n)[1]!==9*2**(n-5))throw Error(n);

```
