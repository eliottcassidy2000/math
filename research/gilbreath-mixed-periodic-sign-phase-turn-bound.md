# A square-root saving in the mixed periodic-sign Gilbreath bound

For odd prime q, take a packet of consecutive primes greater than q whose first-fold *half-gap* absolute differences are all a fixed nonzero residue modulo q. Suppose its strict signs are a prefix of a mixed period of length q. Then the number of input primes is at most
$
 q^2-(1/4+o(1))q^{3/2}.
$
More explicitly, if t is the number of nonzero residues before the first zero in the extended residue recurrence and n=q−1−floor(t/q), then q−5≤16n²+6n. This improves the order of the saving from the [periodic phase-drift bound](https://github.com/eliottcassidy2000/math/blob/38822fed9d8858ff752229e6019fd49965111af2/research/gilbreath_periodic_sign_flat_residue_discriminant_test.md). The constraint on the sign period remains in force; this is not a general Gilbreath run bound.

## Zero-block indices have few turns

Normalize the prime residues as in the source, so the second difference of r is the strict sign σ_i in {−1,1}. Put C=sum(σ_i) over one period; mixed signs imply C≠0 in F_q. The phase formula at period T=q is
$
 r_{j+kq}=D_j+A_j k,\qquad A_j=B_q+Cj,
$
with D_j=r_j and Δ²D_j=σ_j on the q consecutive phases. There is just one exceptional phase j_* with A_j=0. In all other phases the block index of the unique zero is k_j=−D_j/A_j in the range 0,…,q−1. Since the first floor(t/q) blocks contain no zeros, all these k_j lie in the same interval of n+1 integers. Consequently each neighboring increment lies in [−n,n]. If 2n≥q the claimed inequality is immediate, so assume 2n<q.

On three consecutive nonexceptional phases let a=k_(j+1)−k_j and b=k_(j+2)−k_(j+1). Differencing A_j k_j=−D_j twice gives
$
 A_j(b-a)+2Cb=-σ_j.
$
If a≠b, each ordered pair (a,b) and each sign determines at most one j, since b−a is nonzero modulo q and A_j is injective. Hence there are at most 2(2n+1)(2n)=8n²+4n such turns.

For a=b, the common increment must be one of the two residues ±(2C)^{-1}. Each has at most one representative in [−n,n], and neither can be zero. Thus a straight run of triples has length at most n (successive k_j stay inside an interval of width n). There are at most two runs beginning at the left endpoints of the phase segments split by j_*. Every other run begins immediately after a turn whose *outgoing* increment is one of those at most two special values. There are at most 2·2n·2=8n such turns by the same injectivity argument. We have at least q−5 legal triples, since at most three of the q−2 triples can contain j_*. Therefore q−5≤8n²+4n+(8n+2)n. Finally t≤q²−qn−1 and n≥(√(64q−284)−6)/32 for q≥5. This proves the stated saving, uniformly in the template and the nonzero prescribed residue.

The endpoint difference comes from the slope of a lifted orbit, as with a fixed Collatz parity word, but the estimate uses the bounded *integer representatives of root times* and their second differences. It does not transfer to free Collatz words or uncontrolled prime signs. A concrete next test is whether the observed larger losses come from a stronger no-reuse constraint on successive turns, rather than a different marginal bound for individual phases.

## Finite replay

The first-zero prefix maxima for q=3,5,7,11,13 are 7,18,35,82,112, respectively (input terms, not signs). The inequality is verified on every seed and mixed word at these sizes:
```js
const mod=(x,q)=>((x%q)+q)%q;
for(const q of [3,5,7,11,13]){
 let max=0;
 for(let w=1;w<2**q-1;w++)for(let x=1;x<q;x++)for(let y=1;y<q;y++){
  let a=x,b=y,t=2;
  for(;t<q*q;t++){
   const c=mod(2*b-a+((w>>((t-2)%q))&1?1:-1),q);
   if(!c)break;
   a=b;b=c;
  }
  const n=q-1-Math.floor(t/q);
  if(t===q*q||q-5>16*n*n+6*n)throw Error("phase bound");
  max=Math.max(max,t);
 }
 console.log(q,max);
}
```
