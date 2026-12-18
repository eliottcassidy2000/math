# Two Hamilton probes suffice modulo 32; a third is necessary from 64 onward

For any two tournament modules of the **same size**, the isolated module and the marked directed triangle determine their substitution count in every exterior modulo 32. But for every e≥6 there are explicit equal-size modules that agree in **every exterior with at most three outside vertices** modulo 2^e and differ in a matched-pair exterior with four outside vertices. The construction keeps the exact isolated Hamilton count fixed.

This uses the [odd-cycle compression](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tournament-module-odd-cycle-compression-complete-signature.md) and the [minimum exterior read](https://github.com/eliottcassidy2000/math/blob/192fb8603bdc5568a4b368ca8b36598df80c8ddf/research/tournament-module-exact-universal-weighted-path-cover-profile.md). In the notation of the [path-cover basis](https://github.com/eliottcassidy2000/math/blob/7659fae80ddcc43c4c6bfd6c91f0cf465a806c32/research/hardy-tournament-modular-path-cover-probe-basis-and-mod16.md), P_r(U) counts unordered r-path covers, and the rth read is weighted by r!(r−1)!.

## Why the third probe is redundant modulo 32

Write H=P₁(U), and let C_U(z) be the compression polynomial of a k-vertex module. The empty cycle selection contributes z^k, while every other coefficient is even and every exponent l is congruent to k modulo 2. For `S(l,r)` a Stirling number of the second kind, the full expansion from the [Grinberg–Stanley Hamilton-path formula](https://arxiv.org/abs/2307.05569) is

    P_r(U) = Σ_l [z^l] C_U(z) S(l,r).

For all l≥3, S(l,2)≡−1 mod 4; mod 4, S(l,3) equals 1 for odd l≥3 and 2 for even l≥4. These follow from S(l,2)=2^(l−1)−1 and the Stirling recurrence. Since the nonempty-cycle coefficients are even, reading the Stirling weights modulo 4 suffices for their contributions modulo 8. At fixed k this gives

    P₃−S(k,3) ≡ −(P₂−S(k,2))                       mod 8, k odd;
    P₃−S(k,3) ≡ H−1−(P₂−S(k,2))                   mod 8, k even.

At l=1 both odd terms have zero Stirling factors; at l=2 the even identity has S(l,3)=0 and 1−S(l,2)=0, as required. At l≥4 even, 1−S(l,2)=2 mod 4, the same as S(l,3).

At modulus 32, the raw weighted profile could read P₃ mod 8 (factor 12) and P₄ mod 2 (factor 144). The formula recovers the former from H and P₂. The latter is always S(k,4) mod 2 at fixed size, by the even compression terms. All r≥5 are automatically divisible by 32. Thus H mod 32 and P₂ mod 16 suffice. The triangle reads 3H+2P₂, so the claimed two physical exteriors give exactly those two residues.

## A third probe really is necessary at every finer dyadic modulus

The five-vertex masks 76 and 69 from the compression note have polynomial difference 2z³−2z. Adjoin L−1 transitive vertices on one side, with all cross-arrows oriented consistently, where L=e−1≥5. No directed cycle uses a cross-arrow, so this ordinal sum multiplies both polynomials by z^(L−1). The modules now have L+4=e+3 vertices, exact H=15, and polynomial difference

    ΔC(z) = 2(z^(L+2)−z^L).

Their first three cover differences are respectively

    ΔP₁=0,
    ΔP₂=3·2^L,
    ΔP₃=8·3^(L−1)−3·2^L.

These follow directly from the Stirling formulas for one, two and three blocks. The weighted second difference has valuation L+1=e, and hence disappears modulo 2^e. The weighted third difference has valuation exactly 5: the displayed third difference has valuation 3 and its probe multiplier is 12. Three visits require at least four outside vertices, so every smaller exterior reads equal residues and the four-outside matched-pair probe separates them. At e=6 this gives nine-vertex modules, with ΔP₂=96 and ΔP₃=552, and the separating exterior difference is 32 mod 64. No claim is made that nine is the smallest possible module size.

```js
for(let e=6n;e<=128n;e++){
 const L=e-1n,M=1n<<e;
 const p2=3n*(1n<<L),p3=8n*3n**(L-1n)-p2;
 if((2n*p2)%M||12n*p3%64n!==32n)throw Error("separation");
}
```

The resulting hierarchy is about how many visits an exterior must make to read a module, not the time evolution of the Rule 30 row.
