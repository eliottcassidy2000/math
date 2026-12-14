# Erdős–Straus probe banks inherit the far-wheel occupancy law

Fix finitely many offsets q_i≡3 mod 4 and one reduced input phase p mod B, with B a multiple of 4 and of every q_i, and the phase 1 mod 4. Each row fixes x_i=(p+q_i)/4. Fix any additional already-known divisor blocks using the base phase (enlarge B to include the needed prime powers). Let the finite new probe bank consist of primes l not dividing B for which the q_i are pairwise distinct modulo l. In this fixed-phase CRT law, the fresh probes give two exact conclusions:

1. The set of rows hit by at least one new probe has the [far-prime skip-flag law](https://github.com/eliottcassidy2000/math/commit/b0fe3c39841543c4e0b105cc4a370b6d64f5be2b), with one labeled box per row. Its number of hits is Poisson-binomial, and its flag law is strongly Rayleigh.
2. For **any row-by-row monotone certificates** built from the revealed factor copies, the success events are negatively associated, even when the probes supply full prime-power valuations. In particular the probability that none of the rows is certified is at most the product of the marginal probabilities of not being certified. This is an upper bound, not an independence approximation.

An example of a monotone certificate is to form all divisor ratios of the known block of x_i and test for any of −1,−p,−p⁻¹ modulo q_i. Those targets stay fixed by the base phase. Each newly established factor can only enlarge the ratio set, so the statement applies equally to an antipode-only certificate or the full translated test. It does not discuss row successes that require unknown factorization data.

This transfers the [wheel occupancy law](https://github.com/eliottcassidy2000/math/commit/fb7b9eb9e3119499bb378d93079ca203d03789d2) to the [shared-valuation CRT bank](https://github.com/eliottcassidy2000/math/commit/8ab38a1b81e2cb41573d06074172fef9656e3209). Unlike unconditional multiplication, it allows simultaneous row comparisons *after* the actual shared phase is fixed.

## Proof and collision warning

Condition on p being a unit modulo each new l, as holds for primes p outside the finite list. Each l hits row i just when p≡−q_i mod l, with probability c_l=1/(l−1). These are distinct nonzero residues, so the l-layer supplies one row or none. Layers are independent by CRT. Therefore the hit-set rank law is the wheel occupancy projection with independent categorical throws, and the preceding real-rootedness proof applies.

For the stronger certificate claim, the complete array of per-prime hit bits has a generating polynomial that is a product, over l, of nonzero linear forms with nonnegative coefficients and disjoint incidence variables:
```
product_l [1−k c_l + c_l sum_i z_(l,i)]
```
where k is the number of rows. Each form is stable, including when its constant is zero, so the product is strongly Rayleigh. By [Borcea, Brändén and Liggett, Theorem 4.9](https://www.ams.org/jams/2009-22-02/S0894-0347-08-00618-8/S0894-0347-08-00618-8.pdf), it is negatively associated.

Conditional on a hit in row i, its valuation has tail Pr(V≥e | hit)=l^(1−e), e≥1. Represent this by an independent geometric mark at every incidence, kept only if the hit bit is one. This gives exactly the same joint law at every finite truncation, since distinct l-coordinates are CRT-independent, and hence also the limiting marked law. Conditional on the hit array, geometric marks for disjoint groups of rows are independent; integrating out those marks turns any increasing (or decreasing) bounded test in a row group into an increasing (or decreasing) test in its own hit bits. Negative association applies to those disjoint groups. For the product upper bound use the decreasing indicators of uncertified rows and induction. Probabilities can be interpreted exactly as finite residue proportions for truncated valuations, or as limiting relative prime densities for any fixed finite set of probes by [prime equidistribution in fixed progressions](https://doi.org/10.1007/BF01218882). For the untruncated law first take the input limit at fixed valuation depth, then let the truncation grow; a tail of depth e at a fixed l has limiting mass at most k/((l−1)l^(e−1)).

If a fresh prime l divides a difference q_i−q_j, its bit can activate multiple rows in the same lift, and the statement need not hold. Such primes can instead be inspected and fixed as part of the common phase, after which one can apply the inequality to the remaining probes and average the conditional bounds. This does not certify any prime outside the union or improve unrestricted Erdős–Straus bounds.

## Exact two-row check

Take q_i=3 and 23, with no additional forced divisors. Fix p≡1 mod 4 and p≡1 mod 3. With probe 11 and p≡12 mod 23, a hit certifies its own row: 11 supplies −1 in row 3 and −p in row 23. The hit residues are 8 and 10 modulo 11, distinct, so both fail with probability 4/5, below the marginal product 81/100. Now take probe 5 and fix p≡18 mod 23 instead. A hit again certifies its own row in the same way, but both hits are the residue 2 modulo 5. Both rows fail with probability 3/4, **above** their marginal product 9/16. Here “fail” means only these probe certificates do not fire; it does not mean the row has no decomposition.

```js
function classes(l,u23){
 const qs=[3,23],ps=[1,u23],counts=[0,0,0,0],mod=(x,q)=>(x%q+q)%q;
 for(let t=1;t<l;t++){
  let mask=0;
  for(let i=0;i<2;i++){
   const q=qs[i],p=ps[i],D=t===mod(-q,l)?[1,l%q]:[1];
   const pinv=Array.from({length:q-1},(_,j)=>j+1).find(x=>p*x%q===1);
   const T=[-1,-p,-pinv].map(x=>mod(x,q));
   if(D.some(u=>D.some(v=>T.some(g=>mod(u-g*v,q)===0))))mask|=1<<i;
  }
  counts[mask]++;
 }
 return counts;
}
if(String(classes(11,12))!=="8,1,1,0"||String(classes(5,18))!=="3,0,0,1")throw Error("probe example");
```
