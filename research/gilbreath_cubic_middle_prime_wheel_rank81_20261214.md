# A polynomial middle of degree at most three has prime-wheel rank at most 81

The [two-hole wheel test](https://github.com/eliottcassidy2000/math/blob/cac29d044a0ed4950e33bd9f4573f4487d8d22cc/research/gilbreath_two_hole_prime_wheel_mixed_apex_20261214.md) says that exactly two missing residues of the fixed middle are necessary and sufficient for a genuinely coupled prime-local admissibility mask. The [quadratic admissibility barrier](https://github.com/eliottcassidy2000/math/blob/ef03868fe743190a1bef092d6906d355269f5065/research/gilbreath_actual_gap_wheel_period_obstruction_and_quadratic_barrier_20261214.md) showed why long nonconstant top-gap patterns can pass every prime test. Here is an all-length locality bound for the two-end interaction of polynomial patterns, one degree beyond that case.

Let the N fixed middle offsets be f(0),...,f(N−1), with f an integer polynomial of degree at most 3 and N≥7. Assume valid increasing even offsets if this is used as a gap tape. Then the **only possible two-hole primes are 3,5,7 and N+2, if N+2 is prime**. All others either prohibit the entire middle, impose separate endpoint filters, or impose no constraint. Thus the joint wheel admissibility matrix on complete CRT residue grids has rank at most 81 over every field. The bound is attained. It is a rank bound for prime-local admissibility, not for the actual occurrence of consecutive prime packets.

## Cubic image lemma

For p>3 a cubic with nonzero leading coefficient is affinely equivalent over F_p to t^3+a t. If a=0 it is either a permutation or misses 2(p−1)/3 residues. If a≠0 its image has size (2p+χ_p(−3))/3. For the proof, distinct x,y collide exactly when x²+xy+y²=−a. This nonzero conic has p−χ_p(−3) ordered solutions before removing the diagonal (complete the square and use the elementary quadratic-character sum, equivalently factor the split norm). Let n_i be the number of values with i distinct preimages. The removed diagonal solutions correspond exactly to the n_2 values with a repeated root: critical roots are nonzero, their two critical values are distinct when the roots exist, and the third root of a cubic with two distinct roots is repeated. Hence

    2 n_2 + 6 n_3 = p − χ_p(−3) − n_2,
    n_2 + 2 n_3 = (p − χ_p(−3))/3.

Subtract the last expression from p to get the image size. A nonpermutation reduced polynomial of degree ≤3 therefore misses at least three residues for any p≥11: a nonconstant quadratic misses (p−1)/2, and a constant misses p−1. This bound holds even on an incomplete interval of parameters. If instead the reduction permutes, a run of N consecutive parameters meets exactly min(N,p) residues. It leaves exactly two holes only at p=N+2. An even offset tape has no interaction at p=2. Each two-hole prime has rank three and CRT tensors the masks, giving 3^4.

## Rank 81 is sharp

For any prime P≥11 take N=P−2 and offsets

    f(j) = 6(P j^3 + j).

They increase, are even, and have positive quadratic half-gaps. At 3 the middle is constant and omits two residues. At 5 and 7 the generic cubic image lemma gives exactly two holes; all these primes see a full period (N≥9). At P the polynomial is the nonzero linear map 6j, with exactly the two incomplete-period holes. At every other p>3 the reduced cubic has a nonzero depressed linear coefficient and is not a permutation, so no prime rules out the middle. This realizes the four rank-three factors on full residue grids. For the simpler fixed polynomial 6(j³+j), the mixed set is exactly {3,5,7} at all N≥7, so rank 27 is attained with one fixed rule as N grows.

This gives precise input for the [joint Laurent gate](https://github.com/eliottcassidy2000/abstract-structures/blob/a804533a5eb201d38734af96170121ff25ddbc7b/cards/marked-ray-escape/gilbreath-two-boundary-laurent-gluing.md) rather than independent survival weights. It does not bound the density or length of actual polynomial prime packets, and it does not certify the anchored Gilbreath wall. In particular a conditional Dickson realization at any *fixed* length is not an unconditional infinite prime packet.

```js
const mod=(x,p)=>(x%p+p)%p,pr=p=>p>1&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,i)=>i+2).every(d=>p%d);
function holes(P,N,p){const a=new Set();for(let j=0;j<Math.min(p,N);j++)a.add(mod(6*(P*j*j*j+j),p));return p-a.size}
for(let p=5;p<=101;p++)if(pr(p)){
 const c=Array.from({length:p},(_,j)=>mod(j*j+3,p)).includes(0)?1:-1;
 for(let a=1;a<p;a++){const v=new Set(Array.from({length:p},(_,j)=>mod(j*j*j+a*j,p)));
 if(v.size!==(2*p+c)/3)throw Error('cubic image');}
}
for(let P=11;P<=113;P++)if(pr(P)){
 const N=P-2,v=[];for(let p=3;p<=P;p++)if(pr(p)){
 const h=holes(P,N,p);if(!h)throw Error('bad middle');if(h===2)v.push(p);
 }
 if(v.join()!==[3,5,7,P].join())throw Error('wrong palette');
}
console.log('Verified cubic image counts through 101 and four-prime rank examples through 113');
```
