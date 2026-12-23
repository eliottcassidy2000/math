# Every complete signature bank is literally a Rule-90 prime-span construction

2026-12-23. Completes the realization side of Euler's all-d zero-sum tariff (07e0f624c04abd0c51c16d971c55a2b7fc5e1c68) and the Fano three-to-five marked parity theorem (591190bcf138243197d80a2b3b478a8665b9ef03). This holds for every dimension d>=2, at actual consecutive-prime windows in the positive-integer adjacent-span observation model.

## Pascal digit decoder

Let W=2^d−1. Take W independent positions indexed i=0,...,W−1 (i runs through 0,...,2^d−2). Use d Rule-90 parity outputs, all starting at coordinate zero, with distinct depths
  t_j=2^d−1−2^j, 0<=j<d.
Each is at least one and at most W−1. Lucas's binary identity says binom(t_j,i) mod2 is 1 iff i is a submask of t_j. Since t_j has every one of the d bits except bit j, the coefficient is precisely 1 − bit_j(i); the condition already guarantees i<=t_j. Thus the signature of position i is the bitwise complement of i among d bits, running through EVERY nonzero signature exactly once. This is the complete signature bank with no search and uses the smallest possible number W of independent component bits.

If one wants component length D=2^q, replace each position by one contiguous component of D gaps and retain every adjacent two-gap sum within it. Use outputs at depths D t_j and start zero. Frobenius in F2 gives (1+X)^(D t_j)=(1+X^D)^(t_j), so the same complement signature occurs on the D-spaced first site of each component. Within a component the unknown alternating transport parameter adds the same parity bit at every site. Thus the full signature bank is preserved under dyadic dilation, provided each component has both parity choices feasible.

## Actual prime-span realization with only two gaps per component

Set D=2. For ANY consecutive-prime window strictly beyond the triple 3,5,7, partition its 2W positive half-gaps into W adjacent pairs, and observe the sum in each pair. A pair of positive half-gaps can have total2 only if both equal1, i.e. if three consecutive odd primes have gaps2,2. Beyond 3 this cannot occur, since one of three successive odd integers with step2 is a multiple of3. Thus every retained pair sum is at least3. Its positive-integral feasible family (x,S−x), 1<=x<S, has both root parity choices. The components are independent in this observation model.

The d outputs at depths 2t_j across the same actual prime window now have the entire bank of W independent nonzero signatures. This is an actual prime-tape information geometry, not merely a synthetic array; alternate positive-integral tapes are not claimed to be prime-realizable. The tape has exactly 2(2^d−1) half-gaps, minimal if each signature is required to use a disjoint component of length at least two.

## Exact tariff and dimension transition

By the zero-sum partition theorem, the complete bank has W−floor(W/3) necessary and sufficient pair-XOR queries: even-dimensional full banks partition into 3-point F4 lines, odd-dimensional banks partition into triples plus one four-point block (Euler). Unrestricted linear XOR queries need d, and raw singleton parity bits need W. In d=3 this gives the Fano 3 versus5 versus7 distinction; the tape has 14 half-gaps, and the three depths are 12,10,6, all starting at its first position. For an illustrative concrete window use the first fifteen consecutive odd primes beginning at 11:
  11,13,17,19,23,29,31,37,41,43,47,53,59,61,67.
Every adjacent paired half-gap sum is >=3, and the columns are the seven nonzero ternary signatures in descending ordinary binary order.

Exact finite replay of the coefficient identity:
```js
for(let d=2;d<=16;d++){
 const W=(1<<d)-1,cols=new Set;
 for(let i=0;i<W;i++){
  let c=0;
  for(let j=0;j<d;j++){let t=W-(1<<j);if((i&t)===i)c|=1<<j}
  if(c!==(W^i)||!c)throw Error("signature");
  cols.add(c);
 }
 if(cols.size!==W)throw Error("bank");
}
```

The archive links are unusually literal here: the 2^d−1 Paley/Fano odd-cycle clock becomes the complement-decoder address register; the Pascal/Baer quotient supplies the complete bank, not an assumed generic rank; and the guarded Ferrers/Zeckendorf block dilation preserves the raw direction even after a coarse paired sum is selected. In Gilbreath terms, the parity lane is an exactly priced information source with a real prime-tape realization. This is not a proof of nonlinear coldness at those widths.
