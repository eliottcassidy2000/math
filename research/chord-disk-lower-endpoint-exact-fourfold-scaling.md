# The lower chord-disk endpoint has exact fourfold scaling

Complement the [upper-tail law](https://github.com/eliottcassidy2000/math/blob/16a82aace021ade86524ad81ebabfa030f331e10/research/chord-disk-hamilton-endpoint-product-sharp-upper-tail.md). Let X be the [Doob-walk register](https://github.com/eliottcassidy2000/math/blob/2c227613f133f04efac50f2e4a1fdc24237d60fe/research/chord-disk-hamilton-endpoint-product-law.md) with lower endpoint a=4/3. For U=X−a and its distribution function F, we have

    F(t) = F(4t)/4   for 0<=t<1/6.

Indeed the first step is up. If the second is also up, the register is at least 3/2, and in particular cannot enter the given window. The up-down prefix occurs with probability 1/4, returns to height zero, and gives X=1+X'/4 with X' an independent fresh register under that conditioning. Subtract a=1+a/4 to obtain the identity.

The ratio F(t)/t does **not** converge as t decreases to zero. For a concrete check, F(1/6)=1/4: all up-down registers have X≤3/2, and up-up registers are ≥3/2; equality has probability zero. Compare it with t=5/24, for which X≤37/24<25/16. Every up-up register has X≥3/2+(4/3)/16=19/12: the minimizing suffix takes two down steps and then alternates. Hence F(5/24)=1/4, which gives ratio 6/5 rather than 3/2 at t=1/6. These different ratios recur on their respective four-adic scales. This lower endpoint has bounded log-periodic variation rather than the logarithmic enhancement seen at the upper endpoint.

For Y independent of X and V=Y−a, fix 0<t<1/6. The same prefix condition at both ends gives the exact identity for the sum
     
    Pr(U+V<=4^(−k)t) = 16^(−k) Pr(U+V<=t).
     
For the product, let T=a(U+V)+UV=XY−a². If a fixed ε>0 satisfies ε/a<1/6, then on T≤4^(−k)ε both registers must start with k copies of up-down. Condition on these prefixes and scale U,V by 4^k. The scaled event is a(U+V)+4^(−k)UV≤ε. By continuity of the sum law (each register has no atoms), this gives
     
    lim_(k→∞) 16^k Pr(T≤4^(−k)ε) = Pr(U+V≤ε/a).
     
These are limiting endpoint laws, not finite-radius uniform estimates or coverage of individual Hamilton counts.
