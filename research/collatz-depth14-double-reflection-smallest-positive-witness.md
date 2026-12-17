# Smallest positive witnesses of the first depth-14 double reflection

Use [Riemann's two actual reflecting clocks](https://github.com/eliottcassidy2000/math/blob/1234082ec4c92e8849694f6fa4145ddc50de7312/research/collatz-ternary-depth14-first-double-reflection-and-fast-deep-census.md). Its common center 4671776 mod 3^14 is enough for compatibility but does not give the height of the first pair. The full centers and clock lengths are
```
prime          period        full center
334281703411   167140851705   150716024966
1372415558923  686207779461   480181278593
```
Consequently the common sum S=e+f is 15932852404804091 modulo 23979530853264645. For distinct mod-3^14 targets each equality must be via the reflection branch, giving exactly this condition on S. The smallest possible maximum of e,f for positive e,f≡1 mod 3 with distinct targets is **7966426202402047**, attained by the pair (7966426202402044,7966426202402047). If the first thirteen ternary digits must also agree, the smallest such maximum is **7966426203199207**, attained by (7966426201604884,7966426203199207); its mod-3^14 targets are 3930211 and 741565.

Proof: the minimum positive S is the displayed representative. It is odd, so the positive difference Δ=f−e must be odd. For the unrestricted target comparison it must be divisible by 3 but not 3^14, with minimum 3; for agreeing first thirteen digits it must have 3-adic valuation 13, with minimum 1594323. Both yield positive integers in the lane. Every subsequent possible sum increases the maximum beyond either displayed value, since the lcm is larger than either chosen difference.

## Efficient replay and exact finite-height count

From a projected center b=4671776 and a row of period L, solve in the residual subgroup:
```
(V^(3^14))^j = R V^(−b),       c=b+3^14 j.
```
Its orders are only L/3^14=34945 and 143469 respectively, so even a direct residual scan suffices. For each listed row the equation V^c=R can instead be checked by repeated squaring of norm-one pairs (x,y) in the ring with √6. Use V=(49,20), R=(73,−28)/25, product (x,y)(u,v)=(xu+6yv,xv+yu), reduced mod the row prime. CRT gives the stated sum. This retains the common overlap before solving the residual scales.

For a cap H, the exact number of unordered positive witness pairs with the first thirteen digits fixed equal is obtained by summing over S in the displayed CRT class with 2≤S≤2H. For each S put X=min(S−2,2H−S), U=floor(X/3^13) and η=S mod 2. Count integers 1≤j≤U with j≡η mod 2 and 3∤j; multiply each j by 3^13 for Δ. Equivalently the summand is A_η(U)−A_η(floor(U/3)), where A_0(U)=floor(U/2) and A_1(U)=ceil(U/2). The lane follows from S≡2 mod 3 and Δ≡0 mod 3. Thus abstract compatibility, a height-cutoff witness, and the count above the cutoff are three different readouts.

Lenses: [parity-split target distance](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/parity-split-weak-clock-can-protect-strong-address.md) separates the physical parity; [residue precision](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) computes only the needed projected coordinate before lifting; [marked overlap gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) distinguishes common projected compatibility from the least positive representative. These are exponent addresses, not Collatz seeds or a longer inverse exclusion.
