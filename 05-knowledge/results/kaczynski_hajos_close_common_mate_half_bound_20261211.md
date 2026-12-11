# Two short-cycle lengths close the common Hamilton-mate half bound

2026-12-11. For any two distinct perfect matchings, at most half the Hamilton mates of one are Hamilton mates of the other. Equality occurs exactly when the relative alternating union, after contracting shared edges, is a single 4-cycle or a single 6-cycle.

This closes the residual gap in [Hadamard's reduction](hadamard_hajos_fourteen_port_component_half_bound_20261211.md). That reduction combines the exact short-component kernels (a part at most seven), Euler's single-component theorem, and [the bound for residual size at least 35](hadamard_hajos_half_bound_large_residual_20261211.md). The only remaining partitions are mixtures of parts at least eight with total residual size m from 16 through 34. One fourth-order Bonferroni bound clears all of them without enumerating the partitions. This is a theorem about the fixed matching-type interface, not about deterministic Hajós decompositions.

## The useful factor was available on both signs

Use only potential B-cycle sizes one and two, so a collection of n₁,n₂ distinct marked cycles prescribes r=n₁+2n₂≤8 edges of the mate Q. Put h=n₁+n₂ and w=2^(−n₁)4^(−n₂)/(n₁!n₂!). In Hadamard's short-component sieve the expected collection count has the prefactor w m/(m−r). The compatible fraction is at most one and at least max(0,1−U), where

    U=min(r(r−1)/(m−1), (r−n₁)/(2(m−1))
                       + [(r)_3+(r)_4/2]/[(m−1)(m−2)]).

These bounds are uniform for the residual partitions here: the A graph on contracted B blocks is simple since there are no doubled components, and the incompatible forced matchings either contain an A-edge or force at least two internal A-edges. The displayed two bounds are respectively the union bound for any full internal A-edge, and the split count for those two events. See the marked 2-/4-/6-cycle sieve in the prior note for the counting argument, which applies without change when n₃=0.

In the fourth-order upper Bonferroni sum for the probability of no marked cycle, use the exact prefactor on **both signs**. For even h use the upper compatible fraction 1, for odd h use the lower fraction max(0,1−U). The earlier cutoff discarded m/(m−r) on the negative terms in order to obtain an easy monotonic estimate. Keeping it makes the finite gap disappear. At m=16 the upper bound is about 0.494944 and the rational replay below certifies strict <1/2 for every m=16,...,34.

The equality claims follow from the short-component kernel: with a 4- or 6-cycle one gets strict inequality if any other residual component remains; the lone 4-/6-cycle counts give equality. Other short components are strict, and large mixed residuals are strict by the two Bonferroni bounds. [Euler's single-component bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796984833316369) (for a component of eight or more edges) is also strict.

```js
const plus=([a,b],[c,d])=>[a*d+c*b,b*d];
const neg=([a,b])=>[-a,b],mul=([a,b],[c,d])=>[a*c,b*d];
const lt=([a,b],[c,d])=>a*d<c*b;
const fac=n=>{let z=1n;for(let i=2;i<=n;i++)z*=BigInt(i);return z;};
const fall=(r,k)=>{let z=1n;for(let i=0;i<k;i++)z*=BigInt(r-i);return z;};
for(let m=16;m<=34;m++){
 const M=BigInt(m),one=[1n,1n];let F=one;
 for(let n1=0;n1<=4;n1++)for(let n2=0;n2+n1<=4;n2++){
  const h=n1+n2,r=n1+2*n2,R=BigInt(r);if(!h)continue;
  let t=[M,(M-R)*2n**BigInt(n1)*4n**BigInt(n2)*fac(n1)*fac(n2)];
  if(h%2){
   const u1=[R*(R-1n),M-1n];
   const u2=plus([BigInt(r-n1),2n*(M-1n)],
       [2n*fall(r,3)+fall(r,4),2n*(M-1n)*(M-2n)]);
   const u=lt(u1,u2)?u1:u2;
   const low=lt(u,one)?plus(one,neg(u)):[0n,1n];
   t=neg(mul(t,low));
  }
  F=plus(F,t);
 }
 if(!lt(F,[1n,2n]))throw Error("half fails at "+m);
}
```

## Consequence for large nonsingleton cuts

In Euler's eventual cut-size reduction, the constant beta is therefore exactly 1/2. The extremal small-side size is three: fixing all but four ports gives three completions, whose combined mate neighborhood has size 3d/2 by the [common-port contraction](kaczynski_hajos_common_port_contraction_overlap_20261211.md) to the three-type complete compatibility graph. The reduction bounds the small side by three, since in an optimizing rectangle all pair and triple neighborhood unions coincide and the three sets of mates missed by individual types are disjoint. Thus the eventual largest nonsingleton Hall rectangle has total size N−3d/2+3, with N the number of matching types and d their mate degree.
