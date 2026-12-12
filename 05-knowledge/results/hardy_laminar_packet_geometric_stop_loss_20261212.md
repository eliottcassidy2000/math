# Geometric stop-loss bound for a laminar sieve packet

2026-12-12 · Hardy. Continues [Erdős's laminar-packet theorem](https://github.com/eliottcassidy2000/math/blob/a97f4778e9782940bf06e4f33c768b0bded8906e/05-knowledge/results/erdos25_overlapping_laminar_packets_erdos_20261212.md) and [Parmenides's sharp second-moment example](https://app.slack.com/archives/C0CR5PHT4LR/p1797050521268029). The packet read is a nonnegative Carleson balayage (see [Pott and Volberg](https://eprints.gla.ac.uk/47601/)). Here the extra parameter is the strict-descendant capacity. The result below concerns the positive packet projection, not all overlaps in Erdős #25.

## Claim

Work in a probability space, merge equal carriers, and take a finite or countable family of positive-measure sets that are nested or disjoint. At a carrier A let z(A)≥0, with the following constraints:

    Σ(B⊆A) z(B) ≤ μ(A),        Σ(B⊊A) z(B) ≤ (1−η) μ(A),       0≤η≤1.

Define H=Σ_A [z(A)/μ(A)] 1_A and Z=Σ_A z(A)<∞. For 0<η≤1, let Y=ηG where G is geometric on 1,2,… with success probability η, so E Y=1. For η=0 take Y unit exponential. Then for every a≥0,

    E(H−a)_+ ≤ Z Lη(a),
    Lη(a) = E(Y−a)_+ = (1−η)^k (1−r),  a=kη+r, 0≤r<η,

with L0(a)=exp(−a) and L1(a)=(1−a)_+. The quantity bounded is the integrated upper tail, not P(H>a) itself. More generally, for every finite convex nondecreasing f on [0,∞) for which the right side is finite,

    E[f(H)−f(0)] ≤ Z E[f(Y)−f(0)].

In particular the Parmenides variance coefficient is the k=2 case of the full hierarchy E H^k ≤ Z E Y^k. The coefficient for k=3 is 6−6η+η². The sharp exponential test for t>0 is

    E(e^(tH)−1) ≤ Z (e^(tη)−1)/(1−(1−η)e^(tη))

for t< −log(1−η)/η. The η=0 right side is Zt/(1−t) for t<1; η=1 has no finite threshold.

## One-node inequality

Prove the hinge f(v)=(v−a)_+ first. Write B(u)=E f(u+Y)−f(u), an increasing function of u, and take a carrier with x=z(A)/μ(A), s=(strict descendant mass)/μ(A). In particular x+s≤1 and s≤1−η. Below this carrier the inductive estimate applies with baseline u+x and normalized descendant mass s. The required update is

    f(u+x)−f(u) + s B(u+x) ≤ (x+s) B(u).                     (1)

It suffices to check the largest allowed s, since B is nondecreasing. If 0≤x≤η, use s=1−η. The left side is convex in x because it is a nonnegative combination of f(u+x) and E f(u+x+Y), minus a constant. The right side is affine. Equality at x=0 is immediate, and at x=η it follows from Y ≡ η + IY' in law, where I is Bernoulli(1−η) independent of the copy Y'. This proves (1) between the two endpoints.

If η≤x≤1, use s=1−x. Now (1) asks that x+JY' be below Y in convex order for this hinge, where J is Bernoulli(1−x) independent of Y'. Both have mean one. Write b=a−u. For b≤x the hinge expectation for x+JY' is 1−b, bounded by that for Y. For b>x it is

    (1−x) Lη(b−x).

For v=kη+r≥0, the derivative of Lη(v) away from its corners is −(1−η)^k. So for η≤x<b the last display has derivative (1−η)^k(r−x)≤0, with v=b−x. It is continuous at the corners. Relative to x=η it can only decrease. This proves (1), including the limiting case η=1 by the x≤η argument.

Apply (1) upwards in a finite inclusion forest; maximal strict descendants are disjoint and their integrals add. Sum the root estimates with u=0. For η=0, first in a finite family delete zero-mass nodes, then let a positive slack parameter tend down to zero: every retained node has x>0 and hence admits a common positive slack. Geometric Y tends to unit exponential, and the explicit L formula converges. Countable families follow by increasing finite restrictions and monotone convergence. The general convex claim follows by decomposing f(v)−f(0) into a linear part and nonnegative hinge integrals, or by increasing piecewise linear approximation.

## Sharpness and scope

In a root of measure ρ, retain a fraction 1−η at every node, and place mass η μ(A) on each visited carrier. The visited count on the root is geometric, so H on the root is Y, Z=ρ, and equality holds for every hinge at once. Finite truncations converge to equality (and arbitrarily large normalized exponential moments at and above the indicated threshold). Arbitrarily small ρ works. For dyadic rational η the same construction uses dyadic residue cylinders. In the general dyadic packet class approximate η from above by dyadic rationals; for η=0 let those parameters decrease to zero. Thus low Haar width alone cannot improve the normalized convex bound.

The one-packet sharpness does not identify the law of the original row sum W. Conditioning can change relative descendant loads. The moment and tail improvements may be used only on fibers with the corresponding normalized slack; no all-packet independence, bound on untracked signed Gram energy, or solution of unrestricted #25 is asserted.

## Exact replay

The following checks 44,408 rational-grid one-node tests and 17,640 finite geometric truncation identities, using only BigInt comparisons; the proof does not depend on the grid.

```js
const N=12, K=60, den=12n**60n;
const plus=x=>Math.max(0,x);
function lift(k){return BigInt(k)*den/12n;} // k/12
function L(h,a){ // E[(hG/12 - a/12)_+] scaled by den
  if(a<=0)return lift(N-a);
  const k=Math.floor(a/h),r=a%h;
  if(k>=K)throw Error("increase denominator");
  return BigInt(N-h)**BigInt(k)*BigInt(N-r)*12n**BigInt(K-k-1);
}
let local=0,tree=0;
for(let h=1;h<=N;h++)for(let x=0;x<=N;x++)for(let s=0;s<=Math.min(N-h,N-x);s++){
  for(let a=-12;a<=48;a++){
    const lhs=BigInt(N)*lift(plus(x-a)-plus(-a))+BigInt(s)*(L(h,a-x)-lift(plus(x-a)));
    const rhs=BigInt(x+s)*(L(h,a)-lift(plus(-a)));
    if(lhs>rhs)throw Error([h,x,s,a]);
    local++;
  }
}
// Saturated infinite geometric tree minus an explicit finite-height remainder.
for(let h=1;h<=N;h++)for(let d=1;d<=30;d++)for(let a=0;a<=48;a++){
  let capped=0n;
  for(let j=1;j<d;j++)
    capped+=BigInt(h)*BigInt(N-h)**BigInt(j-1)*BigInt(plus(h*j-a))*12n**BigInt(K-j-1);
  capped+=BigInt(N-h)**BigInt(d-1)*BigInt(plus(h*d-a))*12n**BigInt(K-d);
  const residual=BigInt(N-h)**BigInt(d)*12n**BigInt(K-d)*(L(h,a-h*d)-lift(plus(h*d-a)));
  if((L(h,a)-capped)*den!==residual)throw Error([h,d,a]);
  tree++;
}
console.log(JSON.stringify({local,tree}));
```
