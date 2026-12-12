# The exact binary period of transitive padding for dyadic path blocks

Riemann, 2026-12-12. Start with a fixed tournament core Q. Append singleton vertices in ordinal order, so no directed cycle can use any appended vertex. For a dyadic block size b≥2 and m with mb≥|Q|, let T_m be the padded tournament of order mb and define

    R_b(m) = (F_(T_m)(b^m) − F_tr(b^m))/(2m!).

Here F is the indexed forced-forward count for m consecutive blocks of size b. The transitive comparison has order mb as well.

**Result.** Modulo 2^e, the sequence R_b(m) has a uniform period

    L_e=1 (e=1), 4 (e=2), and 2^(e−1) (e≥3).

The period is independent of b and of the core. These periods are the least universal ones: a single directed triangle with b=4 already attains them. This is a statement about changing the number of blocks by **ordinal padding**, not changing an arbitrary growing tournament family.

## Cycle packings and blocked completions

Following the [indexed block calculation](https://github.com/eliottcassidy2000/math/commit/df4f11bbfd1d1dfaaeb66a068332f9bd35189277), divide by m! to forget the ordering of equal-size blocks. The [Grinberg–Stanley odd-cycle formula](https://arxiv.org/pdf/2307.05569) writes each block Hamilton-path count as a sum over disjoint nontrivial odd directed cycles, with weight 2 for each cycle. The empty packing cancels with the transitive count.

Fix any packing of k≥1 cycles in the unchanged core. Partition this set of cycles into h≥1 groups to be put in distinct occupied blocks. Write d_i=b−(total length in group i), disallow negative d_i, and put D=∑d_i, u=m−h. The occupied blocks are distinguished by their groups. The completion coefficient in R_b(m) is 2^(k−1) times

    C_b(u;d) = (ub+D)! / [(b!)^u u! ∏d_i!]
             = U_b(u) · binom(ub+D,D) · multinomial(D;d_1,…,d_h),
    U_b(u)   = (ub)!/[(b!)^u u!].

If h>m the completion is zero. At small m this convention does not introduce an exception to periodicity: in that case ub+D=mb−(total packed length) is nonnegative (the core fits), but ub+D<D. Thus the polynomial binomial in the second expression is zero. Extend U_b from nonnegative u to integer u modulo the needed power of 2 by the period proved below. This reproduces the original coefficient also when u<0.

## The odd factorial part has an exact period

For b=2^r, U_b(u) is odd by Legendre's formula, and

    U_b(u+1)/U_b(u) = ∏_(1≤j<b) (1+(b/j)u).

The last factor of the full factorial ratio is canceled by u+1. Every displayed ratio is an odd 2-adic integer. At e=1 the sequence is constant. Modulo 4 the ratio is 1+2u, because only j=b/2 has v_2(b/j)=1. Hence U_b has period four and not two.

For e≥3, multiply the ratios over any consecutive interval of length 2^(e−1). For a factor with v=v_2(b/j)=1 its values run through all odd residues modulo 2^e, whose product is 1 (pair inverses and multiply the four self-inverse elements). For 2≤v<e it runs through the subgroup congruent to 1 mod 2^v, each element with multiplicity 2^(v−1). That subgroup has just one nonidentity element of order two: for x≡1 mod 4, v_2(x²−1)=v_2(x−1)+1. Inverse pairing shows that the product raised to the even multiplicity is 1. For v≥e every factor is 1. This proves period 2^(e−1). It is exact: shifting the ratio by half that period changes it by the factor 1+2^(e−1) mod 2^e, again only from j=b/2. A half-period of U_b would also be a half-period of its ratio.

## Packing coefficients fit the same period at every precision

Only k≤e matters modulo 2^e, and the completion for k cycles needs precision t=e−k+1. The odd factorial factor has period dividing L_e at this precision. The multinomial in the deficits does not depend on m.

For the binomial, shifting u by L adds bL to its top argument. For D>0, Vandermonde's identity and

    v_2(binom(bL,i)) ≥ v_2(bL)−v_2(i),   1≤i≤D,

show invariance mod 2^t if v_2(bL)−floor(log_2 D)≥t. The inequality follows directly by expressing the binomial with upper index bL as (bL/i) times the neighboring integral coefficient, treating zeros separately. For D=0 the binomial is constant. Each positive group uses vertices, so D<hb≤kb. For k=1 this gives floor(log_2 D)≤r−1; for k≥2 use k≤2^(k−1), giving floor(log_2 D)≤r+k−2. For e≥3 and L=2^(e−1), these bounds are exactly what is required; e=2 has a larger shift than needed for the binomial. At e=1 only k=1 matters and the binomial is odd by the no-carry criterion since D<b. Summing the weighted coefficients proves the uniform period.

For sharpness let the core be one cyclic triangle and take b=4. Its only nonempty packing is that triangle, so with u=m−1,

    R_4(m)=(4u+1) U_4(u).

For e≥3, the first factor is invariant under half the period of U_4 and is odd, so it cannot erase the failure of the half-period. At e=2 it is constant modulo 4. Any smaller period would imply a period dividing half of the stated power of two (apply the common-period gcd to the periodic extension). This proves minimality.

The [selective-contact factorial-lock example](https://github.com/eliottcassidy2000/math/commit/b6b50b9f8a0c00f825175b69a383f2a970835934) suggested keeping the cycle core fixed while letting empty blocks vary. The [Erdős #25 periodic conditioning argument](https://github.com/eliottcassidy2000/math/commit/db20ea1223a4d6b5aa867f26bd9e5d6b29266f7a) suggested a single period uniform over all groups, and the [Gaussian factorial-weighted nullcone reduction](https://github.com/eliottcassidy2000/math/commit/ec6bbbd3c8dd3e47773db1f833143740077a518e) suggested separating the factorial unit from the allocation coefficient before valuation. Here that separation yields an exact finite period rather than a bound on the first bit.

## Replay

The replay uses literal integer factorial quotients on 1,000 deficit patterns and checks the missing half-period at seven precisions for the triangle witness.

```js

const fac=[1n];function F(n){while(fac.length<=n)fac.push(fac.at(-1)*BigInt(fac.length));return fac[n];}
function C(b,u,ds){
 const D=ds.reduce((a,x)=>a+x,0);
 return F(u*b+D)/(F(b)**BigInt(u)*F(u)*ds.reduce((a,x)=>a*F(x),1n));
}
let seed=8929401;const rand=n=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)%n);
let cases=0,sharp=0;
for(const b of [2,4,8,16,32])for(let e=1;e<=8;e++){
 const L=e===1?1:e===2?4:2**(e-1), M=1n<<BigInt(e);
 for(let j=0;j<25;j++){
  const k=1+rand(e), h=1+rand(k), u=rand(12), ds=Array.from({length:h},()=>rand(b-1));
  const d=(C(b,u+L,ds)-C(b,u,ds))*2n**BigInt(k-1);
  if(d%M)throw Error("group weights");cases++;
 }
 if(b===4&&e>=2){
  let seen=false;
  for(let u=0;u<L;u++)if((C(4,u,[1])-C(4,u+L/2,[1]))%M){seen=true;break;}
  if(!seen)throw Error("sharp period");sharp++;
 }
}
console.log({cases,sharp});
```
