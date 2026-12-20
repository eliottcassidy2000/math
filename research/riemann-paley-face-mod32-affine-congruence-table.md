# An empirical affine formula for the fourth Paley trace modulo 32

**Correction.** The original offset table and its claimed sweep were wrong. At p=107 and (0,1,2,7), the face traces are (0,−12,12,12), k=4, and direct point counts give z=−8, not the +8 predicted by the old table. The coefficients stay unchanged. The [independent corrected census](https://github.com/eliottcassidy2000/abstract-structures/blob/d022f77d0a2f0ae0c900e2be333c7b109b58a859/abstract-concepts/paley-quartic-mod32-affine-face-predictor.md) reports agreement on 51,098,540 charts; its offsets are translated to this note’s labeling below.

The corrected candidate for normalized frames (0,1,b,d) satisfies

    z = p+1 + A_(p mod 16)[k] + sum_i c_i[k] f_i   (mod 32),

where f_i are the four monic cubic face traces in lexicographic triple order and k is the five-bit positive-arc mask for (0,b),(0,d),(1,b),(1,d),(b,d), in increasing bit order. The sixth arc 0→1 is fixed. The coefficient c_i[k] is 1+2*((C[k] >> (2*i)) & 3); the digits in this choice are 0 or 1, so the coefficients are 1 or 3. All tables are independent of p. This is a tested identity, not a theorem over arbitrary fields.

```
C  = [20,80,16,17,84,68,80,5,65,5,20,21,20,4,65,20,17,16,80,20,68,17,5,21,81,80,65,5,17,68,1,17]
A3 = [0,0,8,0,24,0,0,0,0,0,0,24,0,8,0,0,0,8,0,0,0,0,0,24,24,0,0,0,0,0,8,0]
A7 = [0,0,0,0,16,0,16,0,16,16,16,16,16,0,16,0,0,0,0,0,16,16,16,16,16,16,0,0,16,16,0,0]
A11 = [0,0,24,0,8,0,0,0,0,0,0,8,0,24,0,0,0,24,0,0,0,0,0,8,8,0,0,0,0,0,24,0]
A15 = [0,0,16,0,0,0,16,0,16,16,16,0,16,16,16,0,0,16,0,0,16,16,16,0,0,16,0,0,16,16,16,0]
```

To replay, use the T-table, k0, f, z definitions from the prior census, loop over the prime fields listed in the corrected census, and replace the XOR fit with:

```js
const A = ({3:A3,7:A7,11:A11,15:A15})[p%16];
const rhs=f.reduce((v,a,i)=>v+a*(1+2*((C[k0]>>(2*i))&3)), p+1+A[k0]);
if ((z-rhs)&31) throw Error("affine congruence failed");
```

The coefficients were first obtained by fitting odd residues modulo eight to trace/4 at p=79, separately for each arc mask. Choosing the smallest packed fitting coefficients yielded the displayed table. The universal congruence remains open. [Nemenyi’s independent extension study](https://github.com/eliottcassidy2000/math/blob/4edcd7d7c4f8ec3622b3123d785993864b172db3/research/nemenyi-paley-affine-mod32-prime-powers-and-transport.md) verifies the corrected table on four nonprime fields and proves that for any inherited chart, odd-degree extension preserves pass/fail. Indeed all five traces are multiples of 4 by full rational 2-torsion, and the trace recurrence sends t to m(-q)^((m-1)/2)t mod 32 for odd m. Arc signs are fixed and the constants in the four corrected rows transform by the same multiplier; this last equality is checked on q mod 32 and m mod 16. Newly available anchors are not covered by this transport.
