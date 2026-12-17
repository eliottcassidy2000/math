# Singer complements give sharp periodic prime-gap coefficients

The [fixed periodic gap theorem](https://github.com/eliottcassidy2000/math/commit/643616f0450485a52b8a761a0944c902147d6ba7) assigns to a set U of k checkpoint positions on a cyclic half-gap period H the sharp admissible logarithmic coefficient
```
C(U) = k / mean_{b∈(Z/H)^×} (H/gap(bU)),
```
where gap is the largest circular spacing. Translate U to contain zero when reading the gap word; translation does not change the spacing or its coefficient. That theorem also supplies an unconditional upper bound for actual prime runs and only a conditional matching realization (Dickson).

Take a cyclic Singer perfect difference set D in Z/H, H=q²+q+1, |D|=q+1 for q a prime power, and make the checkpoint set **the complement** U. Then k=q² and
```
C(U)=3q²/(q²+q+1).
```
If H is prime, this is the **largest possible coefficient among all k=q² checkpoint sets on that period**, and the extremizers are exactly the complements of perfect difference sets. No optimality for composite H is asserted.

## Why the complement's largest gap is always three

For each unit b, the set bD is again a perfect difference set. There is exactly one ordered pair in bD with difference +1, so **one adjacent pair of holes exists, and no consecutive triple of holes is possible**, since it would give two such pairs. The run of two holes forces a retained spacing of three. Indeed the full spacing multiset of bU is one three, q−1 twos, and q²−q ones. Thus the largest spacing is *the same* in every unit class, and the coefficient follows.

For existence one can use [Singer's original theorem](https://doi.org/10.1090/S0002-9947-1938-1501951-4). The direct field model takes the trace-zero projective points in F_(q³)^×/F_q^×. For a nonidentity multiplier t in that quotient, the two forms Tr(x) and Tr(tx) are independent by nondegeneracy of the trace pairing. Their intersection has dimension one over F_q and gives exactly one common projective point, which is the difference-set property. This is a literal finite-field transfer from a projective line to a periodic wheel, not a claim that its retained sites are already primes.

## Prime H: the finite density inequality

For any set D of q+1 holes let A_b count adjacent ordered pairs in bD. Each ordered pair of distinct holes becomes a +1 pair under exactly one nonzero dilation if H is prime. Hence
```
mean A_b = (q+1)q/(H−1)=1.
```
A consecutive run of r holes needs r−1 adjacent pairs, so gap(bU) ≤ A_b+2. Convexity of the reciprocal gives
```
mean H/gap(bU) ≥ H · mean 1/(A_b+2) ≥ H/3.
```
This proves the bound. The reciprocal is strictly convex, so equality forces A_b=1 for every dilation, which is precisely the perfect difference property when all nonzero differences are units. Thus the optimum characterization is exact. The same proof cannot simply be used for composite H: adjacent pairs count only the differences that are units, and the average can differ from one.

## Four small calculations

```
q     H      one hole set D             coefficient
2      7     0,1,3                      12/7
3     13     0,1,3,9                    27/13
4     21     0,1,4,14,16                16/7
5     31     0,1,3,8,12,18              75/31
```
The Fano example is unusual: the three-track side (gap word 1:2:4) and the four-track complement (2:1:1:3) have **equal** coefficients, although their maximal spacings differ (four and three respectively). At H=21 the 16 tracks are the complement of the actual five-point projective line in a cyclic Singer marking, not a coincidence with a 16-facet frieze count. These period laws neither force periodicity of an actual Gilbreath strip nor imply the full conjecture.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(const [q,D] of [[2,[0,1,3]],[3,[0,1,3,9]],[4,[0,1,4,14,16]],[5,[0,1,3,8,12,18]]]){
 const H=q*q+q+1,cnt=Array(H).fill(0);
 for(const a of D)for(const b of D)if(a!==b)cnt[(a-b+H)%H]++;
 if(cnt.slice(1).some(z=>z!==1))throw Error("not perfect");
 for(let b=1;b<H;b++)if(gcd(b,H)===1){
  const hole=new Set(D.map(a=>a*b%H)), U=[];
  for(let a=0;a<H;a++)if(!hole.has(a))U.push(a);
  const g=[0,0,0,0];U.forEach((a,i)=>g[(U[i+1]??U[0]+H)-a]++);
  if(g[1]!==q*q-q||g[2]!==q-1||g[3]!==1)throw Error("gap multiset");
 }
}
```

See also the [Fano symmetry comparison](https://github.com/eliottcassidy2000/math/commit/8f3b6e894cf8536db3b64958797d5e88c69271fa), which preserves an action rather than wheel pressure. A next question is to optimize these complements at composite periods and understand when nonunit differences permit a larger coefficient.
