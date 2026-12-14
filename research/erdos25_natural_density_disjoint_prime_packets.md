# Natural density in Erdős #25 for disjoint prime packets

Take a #25 system: one class r_m mod m per selected modulus, active at time m, or at any finite time T_m≥m. Let S be a fixed finite core of primes. Assume the remaining primes are divided into disjoint packets P_j with
```
K := sup_j ∏_(p∈P_j) (1+p^(-1/2))/(1−p^(-1/2)) < ∞.
```
Every modulus outside the core has its outside prime support in just one packet. This permits disjoint pairs or uniformly bounded-size packets of primes, arbitrary mixed exponents, and even larger packets with uniformly bounded sums of p^(-1/2).

**The avoidance set has natural density** in either case:
1. The core parts of the moduli all divide one fixed integer B. The residues are arbitrary.
2. Core powers are unrestricted, but every residue is a root modulo its row modulus of at least one of finitely many fixed nonzero integer polynomials.

This is a restricted class of [Erdős problem #25](https://www.erdosproblems.com/25). It neither assumes a bound on packet reciprocal sums across different packets nor proves the unrestricted logarithmic density question.

## One packet: a second moment uniform in all exponents

First assume the core parts divide B and condition on n≡a mod B. Discard incompatible rows. For a compatible row m=d u where d|B, its outside condition is one class mod u in the coordinate n=a+B k. Its measure on the packet's product of p-adic integers is 1/u. Handle u=1 separately as a pure-core row; if active in this stratum it gives avoidance density zero.

Within a fixed packet, let W be the sum of 1/u over retained rows, with multiplicity, and δ the measure of their union. We prove
```
W / (2 τ(B) K) ≤ δ ≤ W.
```
For the lower bound work with a finite subfamily and let Z count its hits. For rows with u≤v write e_p=v_p(u), f_p=v_p(v). If compatible the intersection measure is 1/lcm(u,v); in all cases it is at most
```
(1/u) · ∏ p^(-(f_p−e_p)_+) ≤ (1/u) · ∏ p^(-|f_p−e_p|/2).
```
Indeed log(v/u)≥0, so upward log-distance is at least half total log-distance. For a fixed u and exponent vector f there are at most τ(B) choices of rows, since m=d v and there is just one row at each modulus. Extend f−e to all integer vectors of finite support on the packet; the sum of the last kernel is the product in K. Sum over u and double to include the other ordering. This gives E Z²≤2τ(B)K E Z. Cauchy–Schwarz now supplies the lower bound, and monotone convergence extends it to every packet. The argument keeps multiplicity even when several core moduli produce exactly the same packet condition.

## Separate packets: product in both the divergent and convergent cases

In stratum a, let δ_j(a) be the packet union measure. Finite row sets from different packets are independent in natural density, by CRT. Activation delays change a finite union only finitely. Thus the upper avoidance density in this stratum is at most ∏_j(1−δ_j(a)): first take finite row sets, then increase them to all packet cylinders. If ∑δ_j(a)=∞ or some δ_j(a)=1, this already gives zero.

Otherwise the second-moment comparison implies ∑_rows 1/u<∞ in the stratum. The contribution of any tail of compatible rows through X is at most
```
Σ_(m≤X, tail) (X/(B u)+1)
 ≤ (1+1/B) X Σ_(tail) 1/u,
```
since T_m≥m and u≤m. The tail vanishes in upper density as finite rows are exhausted. This proves natural density and the product formula (the same argument also works if a solvable packet itself has full union measure). Average the products over the B core classes, with zero on classes killed by pure-core rows.

## Unbounded core powers with polynomial root marks

For cutoff L discard all rows whose core contains p^L for any p∈S. The retained system meets case 1. All deleted hits are confined to the fixed periodic union of classes on which F(n)≡0 mod p^L for some core prime and some polynomial on the list. For each p and nonzero polynomial F, these sets decrease in Z_p to the finite set of p-adic zeros of F. Their Haar measures tend to zero. Since there are finitely many p and F, the natural upper density of the omitted hits tends to zero. Thus the truncated densities converge and squeeze the full natural density. In fact any core-row constraint with the same null-tail property suffices; polynomial irreducibility and the divisor-sparsity input are not needed.

## Dictionary and scope

The [polynomial activation result](https://github.com/eliottcassidy2000/each-problem/blob/4974316593c946b36abdc9fc5bf0a8a09662dbeb/erdos-25/polynomial-root-activation-delays.md) controls a window around activation, but not the much later hits. Here the packet partition controls those late hits: a symmetric exponential kernel prices overlaps **inside** each packet, and CRT multiplies **between** packets. The finite core is a shared address which must be conditioned on before either step. [Simplicial carry fibers](https://github.com/eliottcassidy2000/math/blob/bc93ed6d8204a2a305c9dc163c0c6fd040748a60/05-knowledge/results/simplicial_carry_fiber_prescription_20261210.md) makes the same distinction between local marks and addition across them; [the CRT overlap ledger](https://github.com/eliottcassidy2000/math/blob/be02b40cb52fdac480cc058ba9a3626d61ee5779/research/erdos_straus_nonbasic_double_density_spanning_forest.md) motivates pricing all pair intersections rather than assuming independence of overlapping moduli.

## Finite exact replay

32 assignments on core 6 and two mixed packets are checked against full-period brute force. This checks the product formula, not the infinite tail proof.

```js
const B=6, packets=[[35,[5,30,14,105]],[143,[11,66,26,429]]], period=6*35*143;
let times=0;
for(let seed=0;seed<32;seed++){
 const hit=(x,m)=>(x-(seed*31+m*m+17*m)%m)%m===0;
 const core=seed%2?[3]:[];
 let good=0;
 for(let x=0;x<period;x++)if(!core.some(m=>hit(x,m))&&!packets.some(([_,rows])=>rows.some(m=>hit(x,m))))good++;
 let product=0;
 for(let a=0;a<B;a++){
  if(core.some(m=>hit(a,m)))continue;
  let local=1;
  for(const [P,rows] of packets){
   let count=0;
   for(let t=0;t<P;t++)if(!rows.some(m=>hit(a+B*t,m)))count++;
   local*=count;
  }
  product+=local;
 }
 if(product!==good)throw Error([seed,product,good]);
 times++;
}
if(times!==32)throw Error(times);
```
