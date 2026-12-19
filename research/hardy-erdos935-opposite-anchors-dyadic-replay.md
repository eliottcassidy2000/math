# Opposite fifth/cubic anchors: exact dyadic projection and finite replay

This checks the open opposite-anchor subcase in [Weil's locally admissible 15-full shared-channel model](https://github.com/eliottcassidy2000/math/blob/a941351f9f7e8661b8370fb007f7e5e4b50b71b1/research/weil-erdos935-fifteen-shared-remainder-adelic-realization.md). It is a finite exclusion for unit discarded cofactors, not an integral-point classification.

Write the anchor values as x^5 and y^3=x^5+2ε with ε=±1. Every even site in this unit-discard model is divisible by 2^15. Hence the anchors cannot both be even, since they differ by 2. They have equal parity, so both are odd and the middle is even. The middle valuation is exactly v₂(x+ε) because (x^5+ε)/(x+ε) is odd. Its permitted positive exponents form {15,30,…} ∪ {16,31,…}: the first progression is from the 15th-power part, the second also uses a squarefree remainder-1 factor. Thus x≡−ε mod 32768, and v₂(x+ε) is 0 or 1 mod 15, excluding valuations below 15. Among integers in a fixed x≡−ε mod 32768 class, the exact dyadic survival density is (3/4)/(1−2^(−15)), by summing the two geometric series.

Replay: enumerate the first million positive x in each of the two residue classes (discard x=1 if the middle is zero); use the exact middle valuation filter above. Test y³=x⁵+2ε by bracketing the integer cube root. Both signs leave 750,023 candidates for that final check and none is a cube. Thus both opposite orders are ruled out with x≤32,767,967,233. A floating-point seed is used only to initialize the cube-root bracket; the test itself is exact.

```javascript
for (const e of [-1n,1n]) {
  const L=32768n, r=e===1n?L-1n:1n;
  let tested=0, hits=0;
  for(let i=0n;i<1000000n;i++){
    const x=r+L*i, a=x**5n, g=a+2n*e;
    let m=a+e, v=0;
    if(m===0n) continue;
    while((m&1n)===0n){m>>=1n;v++}
    if(v%15!==0 && !(v>=16 && v%15===1)) continue;
    if(g<=0n) continue;
    let y=BigInt(Math.floor(Math.cbrt(Number(g))));
    while(y**3n>g)y--;
    while((y+1n)**3n<=g)y++;
    tested++;
    if(y**3n===g) hits++;
  }
  if(tested!==750023||hits!==0) throw Error("unexpected replay");
}
```
