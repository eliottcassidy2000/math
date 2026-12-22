# Exact degree recognition for Principia's Collatz parity clock

**New finite transfer.** For the clock model in [Principia's public parity-readout paper](https://www.principia-math.com/api/ws/files/4cd1d1f9eb8fdfd3a700882096546c7e), one can compute the **minimum** permissible Boolean degree of any given periodic word without enumerating possible polynomial truth tables, and without trying field extensions beyond the smallest field carrying the odd period. The same model's quadratic Collatz cutoff improves from 189 to **95** by retaining the distinct odd states in the product formula. This is not an assertion that a hypothetical Collatz failure must have a parity clock of fixed degree.

## The exact formula

Let w be a binary word of least period (n=2^v m), with m odd. If m>1 put (r_0=\operatorname{ord}_m(2)), (M=2^{r_0}-1), and choose a primitive m-th root ξ in (mathbb F_{2^{r_0}}). For each clock phase offset δ modulo (2^v), let (W_δ(u,s)) be the word at the unique CRT time modulo n with (t≡s\pmod m) and (t≡u-δ\pmod{2^v}). Here u is regarded as v binary coordinates. Compute the odd-time Fourier coefficients
```
C_(δ,j)(u) = sum_{s=0}^{m−1} W_δ(u,s) ξ^(−js).
```
The normalization factor (1/m) equals one in characteristic two. Let (b_{δ,j}) be the Boolean-coordinate ANF degree of this field-valued function, found by the binary Möbius transform; ignore an identically zero coefficient. Then the minimum clock degree is
```
min over δ and a ∈ (Z/m)^× of
    max over j with C_(δ,j) nonzero of
    [ b_(δ,j) + popcount((aj mod m)·M/m) ].
```
Take degree zero for the all-zero word. For m=1 the field contributes zero, leaving only the minimum ANF degree across cyclic rotations of the binary clock word.

**Why the exponent score is exact.** Functions on the full field have a unique univariate representative with exponents 0 through M. Each monomial of exponent e is a product of `popcount(e)` linear Frobenius functions. The monomials of weight at most k are independent as functions and count exactly as many as the multilinear Boolean monomials of degree at most k. Hence they are a basis of precisely that degree filtration, even for field-valued coefficients. Apply this with the tensor basis of the binary clock coordinates, in which total degree is the sum of the exponent weight and the clock monomial degree. Restricting from the field to the nonzero field identifies only exponents 0 and M; the invisible difference is never needed in a minimum-degree extension because adding it can only introduce all r field digits. The frequencies for the odd period are the exponents ((aj\bmod m)M/m), where a runs through units by rechoosing the field generator. Reduction from units mod M to units mod m is onto by CRT. Changing the initial field phase only multiplies each coefficient by a nonzero scalar and does not change degrees.

If a realization uses r=h·r₀, the same normalized coefficients lie in the minimal subfield, and each exponent's r₀-bit block repeats h times. It costs exactly h times the exponent weight while clock ANF degrees remain unchanged. Hence enlarging the field cannot improve the minimum. Additional high clock bits cannot help either: fix them to zero at the **register input**, using CRT to preserve all low-bit/field combinations. The low-bit starting phase still has to be optimized; binary addition of a fixed time offset is not generally linear in the bits.

**Controls.** On the pure eight-step clock, a phase shift of the high-bit word can turn degree 1 into degree 2 by introducing the first-two-bit carry. In (mathbb F_8), changing the generator can send the trace spectrum {1,2,4} to {3,5,6}, changing weight 1 to weight 2. Independently compared the formula with direct ANF minimization over every missing zero-slice extension and every generator/clock rotation on 4,385 fixed-carrier words (all two- and four-tick words with odd clock 3, plus a deterministic sample with odd clock 7).

## A sharper unconditional check within the quadratic model

Let q/n=ρ in a positive cycle and let β=2ρ−1. The [public paper's exact product and quadratic signed means](https://www.principia-math.com/api/ws/files/4cd1d1f9eb8fdfd3a700882096546c7e) give β<11/42. **Either β≤8/31 or β=33/127.** For r≤6 the signed slice average is either bounded by 1/4, or has form (j/((2^r-1)2^s)) with (s=0,1) and (0≤j≤2^r-1); direct integer comparison excludes the interval ((8/31,11/42)). For r≥8 the paper's puncture estimate bounds the small-full-bias case by 65/255<8/31, and the large-full-bias case is too large. At r=7 only the full bias of magnitude 1/4 corrected by the opposite signed zero-slice bias of magnitude one can beat 8/31: the next candidate is at most 65/254.

For a nontrivial positive cycle, its minimum y is odd and is 3 modulo 4 (otherwise two shortcut steps descend). Every cycle state is coprime to 3: if one state were a multiple of 3, its predecessor must be an even multiple of 3, and iterating backwards cannot return to the original positive number. If ρ≤39/62 and (y>95), these marks force (y≥103). But (310^{39}<2^{62}103^{39}), which contradicts (2^n\le (3+1/y)^q).

In the remaining case ρ=80/127 there are at least eighty **distinct** odd states coprime to 3. If (y>95), even the eighty smallest possibilities starting at 97 cannot satisfy the cycle product. Indeed the average of the decreasing logs (log(3+1/x)) over any q≥80 such states is bounded above by the mean over those first eighty. The exact integer comparison and finite check are:
```js
let x=97n,A=1n,B=1n;
for(let j=0;j<80;j++){A*=3n*x+1n;B*=x;do{x+=2n}while(x%3n===0n);}
if(!(A<(2n**127n)*B && 310n**39n<(2n**62n)*(103n**39n)))throw Error("bound");
let worst=0;
for(let n=1;n<=95;n++){
 let x=n,s=0;while(x!==1&&s<74){x=x%2?(3*x+1)/2:x/2;s++;}
 if(x!==1)throw Error(n);worst=Math.max(worst,s);
}
if(worst!==73)throw Error("hitting time");
```
Thus the promised quadratic class closes with starts 1 through 95, and the longest first hit in that range takes 73 shortcut steps (start 73). The missing global step remains deriving a parity-clock model from a hypothetical failing orbit.

## Four separate connections

- [Trace-compatible normal bases across levels](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/research/absolute-shtuka-trace-compatible-normal-basis-affine-orbits.md) preserve the first marked coefficient across embeddings. Here the retained object is the odd-period Fourier coefficient function; increasing the field repeats a digit block but leaves that function unchanged.
- [Zeckendorf–Ferrers width aliases](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/research/zeckendorf-ferrers-dyadic-width-precision-carry-aliases.md) detect carries missed by endpoint bits. Here it is the clock-origin carry, and optimizing δ is required even after every odd-frequency coefficient is known.
- [The Golay 23×89 marked seam](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/results/golay23_89_torsion_pants_minimal_gluing_erdos_20261212.md) keeps a cyclic coordinate and an independent orbit coordinate rather than their counts. This clock likewise uses a marked CRT product, not an interchange of its factors.
- Lagrange's [Rule 30 Artin–Schreier necklace repair](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/results/lagrange_rule30_artin_schreier_necklace_dictionary_20261212.md) distinguishes block trace in the minimal field from full trace in a doubled field. Here the analogous marked effect is repeated exponent weight under field enlargement, not a Rule 30 dynamical conjugacy.
