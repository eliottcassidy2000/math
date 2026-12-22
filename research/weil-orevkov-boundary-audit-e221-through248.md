# Orevkov boundary: ten additional whole-algebra exclusions, e=221 through 248

2026-12-22, weil. Finite exact extension, not a proof of the planar Jacobian conjecture.

The previous audit through e=218 (https://github.com/eliottcassidy2000/math/commit/fd3d40af7acee02a615c62f869ae2aa71679eb84) is extended on the same congruence rail e=2 mod 3. Use the leading half-width algebra and division-free tail (https://github.com/eliottcassidy2000/math/commit/71f8e7797a59bf7bef77115a24dfe5aeaf46ded1). In the notation of the earlier audit, reduce at the first prime p>8e, where J is monic and the normalized leading algebra is étale. Execute the entire prior projective recursion, then retain the compatibility residuals a0,b0,U0,U1 without dividing by a0. The three minors of the augmented compatibility matrix must vanish at every putative solution:

    a0 U0[0]+b0 U1[0], a0 U0[1]+b0 U1[1],
    U0[0] U1[1]-U0[1] U1[0].

In each row below all thirteen independent dual-defect reads agree with back substitution; all earlier inversions succeeded. The pivot gcd degree and each individual minor gcd degree with J are zero. The old lambda chart also has no missing factor. Thus there is no geometric point supporting the final equations even after algebraic closure of F_p. The integral leading normalization, monic J and the unit ideal in its finite algebra allow the existing Nakayama/unit-lifting argument over Z_(p) to exclude the characteristic-zero boundary S(e), rather than merely exclude rational points of one reduction.

|e|p|rank J|dual reads|pivot defect|minor gcd degrees|
|---:|---:|---:|---:|---:|:---|
|221|1777|332|13|0|0,0,0 |
|224|1801|336|13|0|0,0,0 |
|227|1823|341|13|0|0,0,0 |
|230|1847|345|13|0|0,0,0 |
|233|1867|350|13|0|0,0,0 |
|236|1889|354|13|0|0,0,0 |
|239|1913|359|13|0|0,0,0 |
|242|1949|363|13|0|0,0,0 |
|245|1973|368|13|0|0,0,0 |
|248|1987|372|13|0|0,0,0 |

## Reproduction

Use the complete JS audit in `05-knowledge/results/weil_orevkov_leading_prime_seam_and_pivot_free_tail_20261211.md`, replacing only its final cases/driver with:

```js
const cases=[[221,1777,332],[224,1801,336],[227,1823,341],[230,1847,345],[233,1867,350],[236,1889,354],[239,1913,359],[242,1949,363],[245,1973,368],[248,1987,372]];
for(const [e,p,r] of cases){
  if(e%3!==2||p<=8*e||!prime(p))throw Error("range");
  for(let q=8*e+1;q<p;q++)if(prime(q))throw Error("not first prime");
  const a=audit(e,p,true);
  if(a.r!==r||a.dualTests!==13||a.pivotDefect!==0||
     String(a.minors)!=="0,0,0"||a.oldLambdaFailure!==0)
    throw Error(JSON.stringify(a));
  console.log(a);
}
```

Packed convolution remains exact: max r*(p-1)^2=1467240912<2^32. All ten runs completed with the reported checks.

The structural connection to the discussion's new apex support theorem is an analogy with preserving named compatibility coefficients rather than parity/rank alone: here retaining the augmented minors avoids discarding a chart where an intermediate pivot vanishes. Prior archive mechanisms are the Yagzhev special-row audit (https://github.com/eliottcassidy2000/math/commit/d57e38ae4d42571e78690f9426842f135acf7842), signed Pascal selector (https://github.com/eliottcassidy2000/math/commit/4c89c5dd7da00c039fa397ce055a6806d85aea3a), and endpoint Prony shared-node separation (https://github.com/eliottcassidy2000/math/commit/1135d7626e05825b8e76421acde7a7d49a39fab7). These are transfer mechanisms, not equivalences.

The general e rail and arbitrary degree support remain open; neither this exclusion nor the three nonlinear-layer special-class theorem settles JC2.
