# Full dyadic disks: distinct square roots need three bits, repeated roots can need five

The [unequal-scale, two-read rule at odd primes](https://github.com/eliottcassidy2000/math/blob/b75dacaded34bb192f91d7e72023a67781e05c78/research/collatz-responsive-disk-unequal-scales-two-square-cutoff.md) and [five-move Collatz suffix seam](https://github.com/eliottcassidy2000/math/blob/5ad743f922e0f0a9f4ff4cd027839d51b3b331b9/research/collatz-five-move-common-square-guard-phase-dictionary.md) are different ways of retaining a shared parameter. Here is a stopping rule at 2 for **any number of affine square reads** on a genuinely full common disk. It distinguishes repeated roots from roots that merely collide in a coarse register.

Let t range over a disk of depth s in Z₂. The reads are f_i(t)=2^(a_i) u_i (t−r_i) with a_i≥0, odd u_i and integral roots r_i. Let A=max a_i. Put h=max of 0, s−1 and the pairwise 2-adic distances v₂(r_i−r_j) for **different** roots. If a root lies outside the disk its distance to any t is at most s−1. At precision 2^N compare all the reads on the same t, never one t per read.

* If the roots are distinct, passage at **N=h+A+3** is equivalent to a genuine joint point in Z₂.
* With repeated roots allowed, the universal bound is **N=h+A+5**. Both additive constants are best possible.

## Proof

A nonzero read of valuation v is a square in Z₂ iff v is even and its odd part is 1 modulo 8. Thus N≥a_i+v₂(t−r_i)+3 settles it unless it is zero. At N=h+A+3, all roots whose distance from t has valuation ≤h are already settled, and their verdicts are unchanged under perturbations of t by 2^(h+3). There can be at most one distinct root with distance of valuation >h, by the ultrametric inequality.

If there is only one read at that root, handle it as follows. If t≡r mod 2^(h+3), choose the root itself. Otherwise the distance valuation is either h+1 or h+2. Its parity after slope scaling is already forced by the passing congruence. The known low bits of its unit match the square criterion; altering t in its 2^(h+3) residue class supplies whatever higher unit bits are missing. This leaves every other read settled, and preserves the disk mark because h+3≥s.

With repeated roots at N=h+A+5, an undecided read must satisfy t≡r mod 2^(h+3): if its distance has valuation ≤h+2 the whole square test is already determined. Replace t by r. This makes every read at that root zero and preserves the exact verdict at all other roots. If there was no undecided read, the residue representative already works. This proves the finite cutoffs, not that any Pell coordinate fills the disk.

## Sharp examples

For distinct roots take t and 2(t−3·2^h) on 2^h Z₂, so A=1. Put t=2^h z. If h is even, z even makes the second valuation odd; z odd requires z=1 mod 8 and then the second odd part is 3 mod 4. If h is odd, z must be even and the second unit demands z=4 mod 8, which makes the first valuation odd. At precision 2^(h+3), the choices z=1 for even h and z=0 for odd h pass both. The first veto is 2^(h+4).

For a repeated root take **t, 5t, t−3** on Z₂ (h=A=0). Modulo 16, t=4 works. Modulo 32, the first two reads force t≡0 mod 8: valuation 0 or 2 exposes their incompatible unit classes, while odd valuations already fail. Then t−3=5 mod 8 fails. Moreover every pair passes over Z₂: witnesses t=0 for the first two, t=4 for the first and third, t=20 for the second and third (17 is a 2-adic square). So all pairwise square tests can survive indefinitely even when the triple fails at its sharp finite deadline.

For an exact preprocessing shortcut, if two reads at a common root have the same slope square class, drop one. If two slope classes there differ, that root is forced exactly: check it pointwise against the other reads. This can beat the uniform precision bound when the slopes are given explicitly, not just via local square-test outcomes.

The [phase-key atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/4f81f2f31a2f82200acdf1d380662eaba16dad12/abstract-concepts/phase-keys-and-common-suffix-masks.md) describes the same distinction in inverse tapes: separate feasibility is not common feasibility, and a short code is sufficient only if the whole predicate is invariant under its fibers. A primary affine-itinerary comparison is [Tao, Lemma 2.1](https://arxiv.org/pdf/1909.03562#page=14); no density-to-descent inference is used here.

```js
function witness(reads,s,N){
 const m=2**N, sq=new Uint8Array(m);
 for(let z=0;z<m;z++)sq[z*z%m]=1;
 for(let t=0;t<m;t+=2**s)
  if(reads.every(([a,r])=>sq[((a*(t-r))%m+m)%m]))return t;
 return -1;
}
for(let h=0;h<=8;h++){
 const a=[[1,0],[2,3*2**h]];
 if(witness(a,h,h+3)<0||witness(a,h,h+4)>=0)throw Error("distinct");
}
const a=[[1,0],[5,0],[1,3]];
if(witness(a,0,4)!==4||witness(a,0,5)>=0)throw Error("repeated");
for(let i=0;i<3;i++) if(witness(a.filter((_,j)=>i!==j),0,12)<0)throw Error("pair");
```
