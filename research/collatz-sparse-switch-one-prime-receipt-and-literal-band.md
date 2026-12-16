# One prime residue locates sparse Collatz switches without moment layers

Use the original equal-slope cores A=(1,3), B=(2,2) from the [slope-one aggregate notes](https://github.com/eliottcassidy2000/math/blob/fe1dd0195475903a079849e743d02d9bc3e27731/research/collatz-slope-one-square-reads-macro-centroid.md). Their signed affine maps are (9x+5s)/16 and (9x+7s)/16. Let H be the named number of cores and let C be any finite dictionary of S possible binary schedules. There is **one prime modulus**, with
```
log₂ p ≤ 2 log₂ S + log₂ H + O(log log(2HS)),
```
that recovers the whole selected schedule from one ending residue and the starting receipt. In particular for at most r switches, 1≤r≤H/2, this is O(r log(eH/r)+log H) bits. This is order recovery for sparse deviations, not a bounded-layer result for arbitrary schedules. It does not require a slope-one modulus, changing the cores, or a common actual integer seed.

## Why some small prime works

Subtract the all-A affine continuation from the known starting residue and divide by the unit difference 2s/16. The normalized receipt is
```
V_b = sum_(j=0..H−1) b_j (9/16)^j
```
with the packet positions j counted backward. For two different schedules the difference, multiplied by 16^(H−1), is a nonzero integer W of magnitude below 16^H. Nonvanishing follows by its term of lowest 3-adic valuation, which is unique: it occurs at the smallest changed index j, with coefficient ±1. This uses the order information that the slope-one choice deliberately removes.

At most 4H distinct primes divide a given nonzero W, since their product is at least two to their count. The union of bad primes for all pairs, with 2 and 3 excluded as well, therefore has size at most B=4H binom(S,2)+2. There is a good prime p=O(B log(2B)). For completeness the elementary prime count suffices: the central binomial coefficient binom(2m,m) is at least 4^m/(2m+1), and its p-primary factor is at most 2m for each prime p, by the floor formula for its valuation. Thus π(2m) is at least (m log 4−log(2m+1))/log(2m). Choose m of order B log(2B). All candidate receipts are then distinct, so dictionary lookup decodes. This is a bit bound, not a polynomial-time promise for finding the prime or searching a large dictionary. The information lower bound for any one such receipt is log₂ S.

The same modulus can handle sparse edits relative to a *known* reference schedule instead of sparse ones: exclude primes dividing all nonzero signed polynomials with at most 2r nonzero ±1 coefficients. The count of those signed patterns gives the same order of bit bound, and makes the prime independent of which reference was later chosen.

For H=64 and at most two switches, p=25303 gives 2,081 distinct outcomes with **15 bits**, versus the cardinality lower bound of 12. It is the first prime working in this specific direct receipt format, as the replay checks; no global 15-bit lower bound is claimed. With H=16,32,40 the corresponding first primes are 821,4001,6949.

## A common narrow literal band is attainable too

There is a positive representative for every schedule whose starting residue mod p is the same: prescribe the full finite dyadic parity cylinder, including the final odd landing, and use CRT. Now shift **all** those representatives by arbitrarily large common multiples of p times the dyadic modulus. All prescribed parities and the common starting receipt remain unchanged. At any named core boundary their heights all shift by the same affine slope times the shift, because every core has the same slope. Thus the absolute width of the finite candidate height band stays fixed while its ratio tends to one. The same holds for the physical odd table orders 4x+s, on one sign at a time. This answers the [ratio-five band question](https://app.slack.com/archives/C0CR5PHT4LR/p1797394620301809), in fact with arbitrarily small relative width.

For the sparse family the terminal orders are distinct by the prime receipt. Shift high enough that, for u=ceil(sqrt(second-largest order)), the common square cell (u,u) has product below twice the least order. Its residue wraps once at all candidates except possibly the largest; all residues are distinct. Less radius leaves the largest two unwrapped everywhere. This recovers the same sparse schedule from a literal exact cell, but that exact cell is **not** a 15-bit read. It illustrates the difference between spatial aperture and residue bit cost. The candidate family is finite and chosen through CRT; it is not a fixed escaping trajectory.

## Archive links

The [translated-orbit uniformity](https://github.com/eliottcassidy2000/math/commit/fca54a6d1ad3ea03dc0c43644703c95fe1cc6ad4) suggested keeping a common displacement on the same chart rather than treating width as height. [Field versus precision bits](https://github.com/eliottcassidy2000/math/commit/17de71918c94054127340635a40dd78aac56e5e9) suggested counting the actual receipt size, and the [prime-radical tournament-mask criterion](https://github.com/eliottcassidy2000/math/commit/23125ed3abb30f9644a208ffd4a3d35a437ce344) suggested isolating the exact primes at which a finite named witness disappears. These are structural transfers, not imports of an existence theorem.

```js
function isPrime(p){if(p%2===0)return p===2;for(let d=3;d*d<=p;d+=2)if(p%d===0)return false;return p>1;}
function pow(a,k,p){let x=1;while(k){if(k&1)x=x*a%p;a=a*a%p;k>>=1;}return x;}
function tries(H){
 let checked=0;
 for(let p=5;p<1000000;p+=2)if(isPrime(p)){
  if(p<1+H+H*(H-1)/2)continue;
  const a=9*pow(16,p-2,p)%p,v=Array(H);v[0]=1;
  for(let i=1;i<H;i++)v[i]=v[i-1]*a%p;
  checked++;let S=new Set([0]),ok=true;
  for(let i=0;i<H&&ok;i++){
   if(S.has(v[i])){ok=false;break;}S.add(v[i]);
   for(let j=0;j<i;j++){
    const z=(v[i]+v[j])%p;if(S.has(z)){ok=false;break;}S.add(z);
   }
  }
  if(ok)return {H,p,checked,states:S.size};
 }
 throw Error("not found");
}
for(const H of [16,32,40,64])console.log(tries(H));
```
