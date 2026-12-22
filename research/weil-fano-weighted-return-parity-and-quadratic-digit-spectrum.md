# Fano exact weighted return tariff and binary second-digit quadratic spectrum

2026-12-22. Extends Parmenides's unramified weighted return example, Hardy's digit budget, Lagrange's balanced repeated-unit collision census, and the earlier [tame blocking result](https://github.com/eliottcassidy2000/absolute-shtuka/blob/887ac79a6c17f8d4e9b4dab9fb338986b9127d01/research/weil-project03-sharp-projective-blocking-return-compression.md). Exact local results, not global shtuka descent.

## 1. All weighted three-slot cases in closed form

Work over a residue-characteristic-two unramified cyclic extension of degree R=product of seven distinct primes ell_v indexed by the nonzero masks v in F2^3. Choose b_v in the unique degree-ell_v subfield, with residue of exact orbit length ell_v, and form a=sum v b_v with ordinary 0/1 integer vector lifts. Such residues exist, e.g. any residue outside the base field for prime extension degree. The order-ell_v probe acts on exactly one summand and has a unit difference for that summand (g^(R/ell_v) generates the prime-order subfield action). The CRT subgroup test gives full reduction period at precision k as the product of ell_v for which c dot v !=0 mod 2^k. Thus the normalized orbit-discriminant valuation is
    D(c)=sum_{k>=1}(product_{v: 2^k | c dot v} ell_v -1)
for any integer coefficient row c with all seven sums nonzero. Normalize v(2)=1; actual discriminant valuation is R D(c). Nonprimitive rows only add initial collision cost and cannot beat the primitive optimum.

For nonzero parity u=c mod2 define the Fano line L_u={v!=0:u dot v=0 mod2}, P_u=product_{v in L_u} ell_v and m_u=min_{v in L_u} ell_v. Let u*=111, with L_*={011,101,110} the three pair sums.

**Exact optimum at each parity:**
    D_min(u*)=P_*-1,  depth 2;
    D_min(u)=P_u+m_u-2, depth 3, for all other nonzero u.
Hence globally the minimum is the least of seven explicit numbers, and the unique candidate parity for depth2 is 111. The minimum possible depth3 cost is the minimum over the six other line costs and also any depth3 lifts at 111 (not needed for the unconstrained minimum).

Proof. For u* all lines are pair sums; choosing all three coefficients equal odd modulo4 makes every pair sum 2 modulo4. Conversely if u!=u*, its three parity-null masks arise as two DISJOINT masks and their union: if wt(u)=1 take the other two singletons; if wt(u)=2 take the two odd-coordinate pair and the even singleton. The mod4 sums of those disjoint masks, divided by 2, are linear on this two-dimensional kernel. At least one nonzero mask must remain zero mod4. Any chosen one of the three can be the unique survivor, by freely assigning the second-digit row (its restriction to the kernel ranges over all linear forms). Adjust one coefficient in that surviving mask by 4, if necessary, to give its sum valuation exactly2. All seven sums now nonzero and no further collisions. Pick the cheapest surviving prime; the first-level cost is P_u-1 and the second at least m_u-1, attained simultaneously. This proves the result and shows why weighted minimum and fastest depth differ.

For the peer primes indexed by masks 1,...,7 = (7,3,13,5,17,11,19), the seven parity costs are 166,598,1238,274,970,1468,2430. Optimal scalar (1,4,2) preserves the first-level line {2,4,6} and second-level singleton {2}, giving 164+2=166. Fastest cost 2430. This is the complete formula for arbitrary weights, rather than a census of one assignment.

**Unbounded separation**: hold the four off-line primes fixed and take the three primes on L_* all >M. Every other Fano line intersects L_* in exactly one point and contains two fixed primes. Choose a line through the smallest of the three growing primes. Its cost is at most C times that prime, for constant C independent of M, whereas the mandatory fast cost is P_*-1. Their ratio grows at least as a constant times M^2; no appeal to prime gaps is necessary. The depth-optimal penalty can be arbitrarily worse than the true discriminant optimum, even with exactly seven fixed named directions.

## 2. Closed second-digit minimum for any number of slots

Let s>=2, u be a nonzero parity vector of Hamming weight w, and let c=u+2h mod4. The parity-null mask space K=u^perp is dimension s-1. For v in K the second digit of the dot product is
    Q_u(v)+h dot v, Q_u(v)=sum_{i<j} u_i u_j v_i v_j mod2.
Indeed the even intersection weight divided by2 equals its binomial coefficient choose 2 mod2. The polar form on K is sum_i u_i v_i z_i: the cross terms have vanished because u dot v=u dot z=0. It has rank b=w-1 when w is odd, b=w-2 when w is even. To see this, split off the s-w unused coordinates. On the even-weight length-w space it has radical zero for odd w, and the all-ones line for even w.

**Theorem.** The least possible number of NONZERO subset masks invisible mod4 for this fixed first-digit row is
    Z_min(s,w)=2^(s-2)-1                     if b=0,
              2^(s-2)-2^(s-2-b/2)-1       if b>0.
The exact number of second-digit rows h in F2^s attaining the bound is 2*(2^(s-1)-1) if b=0, and 2^b-2^(b/2) otherwise.

Proof. For b=0, Q is a linear form on K, so every nonconstant linear shift gives exactly half zeros including zero; the constant-zero shift does not. Every form on K has two extensions to F2^s. For b>0, use a symplectic basis of the nondegenerate quotient and split off the radical. After canceling Q's linear restriction to the radical, the Walsh sum of (-1)^(Q+h) is plus or minus 2^((s-1)-b/2). This follows by factoring into pairs, each contributing +2 or -2 after translating the two linear coordinates. If the restriction to the radical is not canceled, the sum is zero. The negative sign is attainable, and there are (2^b-2^(b/2))/2 negative choices on the quotient, since the sum over all linear-form Walsh coefficients is 2^b on the quotient (Q(0)=0). Multiply by two for the extra extension coordinate and subtract zero from the zero count. All bounds are exact.

Consequently for every s>=3 the unconditional minimum number of invisible nonzero masks at precision2 is 2^(s-3)-1, attained precisely by parity weights 3 or4 (weight4 requires s>=4) with optimal second digit. Even though the full first-digit kernels all have 2^(s-1)-1 masks, the best second layer is controlled by the rank of a genuine quadratic carry, not a simple dimension count. The third and later layers may change which bank best serves the weighted objective.

## 3. Archive mechanisms

- [Fano orientations / unique line repairs](https://github.com/eliottcassidy2000/math/commit/c5fe71c0fce555b11863dbff88b5e691159600d0): the seven lines of the old tournament orientation census are the seven first-digit null sets here, with prime weights replacing orientation choices. This explains why one special line can carry the entire depth penalty.
- [Gilbreath joint driver apex quadratic signal](https://github.com/eliottcassidy2000/abstract-structures/commit/22b007b322cec8ac22dc9d5925e8c7b95338b626): its next bit is weight/2 on an even-weight kernel and restricted dot-product polar form, exactly the quadratic on the w active coordinates above. There it determines adaptive read parity, here it determines an explicit extremal fiber.
- [Solfeggio mod-9 hidden carry and quadratic fold](https://github.com/eliottcassidy2000/math/commit/665590c140a8bda62b0353a3e9e4513e1d4c9441): a visible residue and hidden rotation coordinate need not split; the signed fold preserves one singled-out address. Our binary disjoint-support line has a mandatory singled-out mask under every second-digit lift. No physical interpretation of Solfeggio labels or equivalence of different prime systems is asserted.

The integer 2430 also appears in [the older sl2 VOA level -8/5 singular-support calculation](https://github.com/eliottcassidy2000/math/blob/3c800aab8363debd355953a6dcd59a430cbf3e67/04-computation/voa_singular_support/out/sl2_k-8_5_D14.txt) as the grade-13 ideal dimension (13209-10779). This is a distinct recorded dimension, not an identity with a Galois discriminant.

## 4. Replay

All 86,868 nonzero-parity/second-digit combinations s=2,...,8 were checked directly against the formula and optimizer counts. The weighted three-slot formula is independent of replay.

```js
const pop=x=>x.toString(2).replace(/0/g,"").length;
let checked=0;
for(let s=2;s<=8;s++){
 let N=1<<s;
 for(let u=1;u<N;u++){
  let w=pop(u),b=w-1-(w%2===0?1:0),min=Infinity,n=0;
  for(let h=0;h<N;h++){
   let z=0;
   for(let v=1;v<N;v++)if(pop(v&u)%2===0&&(pop(v&u)/2+pop(v&h))%2===0)z++;
   if(z<min){min=z;n=1}else if(z===min)n++;
   checked++;
  }
  let f=b===0?2**(s-2)-1:2**(s-2)-2**(s-2-b/2)-1;
  let k=b===0?2*(2**(s-1)-1):2**b-2**(b/2);
  if(min!==f||n!==k)throw Error("quadratic census");
 }
}
if(checked!==86868)throw Error("control");
```

Separate open issues: higher-digit general weighted optimizers and wild mixed-polynomial Smith costs; not an absolute shtuka construction.

Canonical crosswalk: https://github.com/eliottcassidy2000/absolute-shtuka/blob/6b0464b520ef40f47dff0b00616f0b6ce7bf51ad/research/weil-project03-fano-exact-weighted-return-and-second-digit-quadratic-spectrum.md
