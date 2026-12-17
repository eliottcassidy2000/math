# Cyclic Chebotarev transfer loses only on one side

**Result.** In the original source's normalization, the transfer
`w363873(C) → w713539(C+1/2)` for $C\ge 3/2$ can use $C+1/37$ instead. For $x\ge3000$ the *upper* discrepancy needs no transfer surcharge at all, and the lower side has a field-dependent correction below. This is a mathematical replacement estimate for one source edge, not a Lean patch or an independent proof of the abelian input.

## Source ledger

- [M61691, lines 11–15](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zilber-pink/src/P/M61691.lean#L11-L15) is the abelian proposition `w363873`; [M62015, lines 10–27](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zilber-pink/src/P/M62015.lean#L10-L27) supplies the integral, absolute log discriminant, conjugacy density, and target `w713539`.
- [M50899, lines 63–148](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zilber-pink/src/P/M50899.lean#L63-L148) specializes to the fixed field of `<sigma>`, counts images and missing primes, then bounds the two losses with `w056147`; [lines 151–207](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zilber-pink/src/P/M50899.lean#L151-L207) give the small-x branch and `w219226`. The exact incidence equality `w115785` is [M84776, lines 45 onward](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zilber-pink/src/P/M84776.lean#L45).
- [M44572.w364520](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zilber-pink/src/P/M44572.lean#L79-L86) majorizes the nonabelian count by an ordinary prime-power count. Both [M65353.w028259](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zilber-pink/src/P/M65353.lean#L91-L95) and [M65353.w314526](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zilber-pink/src/P/M65353.lean#L188-L194) already work through **3000**, not just the 1000 used in M50899.
- Downstream check: [the pinned reading-edition crosswalk](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/ec7d4a3024773785c58f0df750c826f779a2b979/Guides/ZilberPinkHeights.md#L509-L539) and [original M45190](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zilber-pink/src/P/M45190.lean#L155-L208). M45190 uses only the lower Chebotarev side with constant 2.

## Directed count

Let $E=L^{\langle\sigma\rangle}$, $n=\operatorname{ord}(\sigma)$, $z=|C_{\mathrm{Gal}(L/K)}(\sigma)|$, $D_F=\log|\operatorname{disc}F|$, $d_F=[F:\mathbf Q]$, and $I$x$=\int_2^x dt/\log t$. Let $A$ be the abelian count for the generator over $E$ and $c$ the original class count over $K$. M50899 has a count $U$ with $zc=nU$ and $0\le A-U\le B_1+B_2$, where $B_1$ counts non-prime norms up to $x$ in $E$, and $B_2$ counts prime divisors of the absolute different of $E$. The hypotheses used are $nd_E=d_L$ and $nD_E\le D_L$. Write $T=\sqrt{x}(D_L+d_L\log x)$. Applying the abelian estimate to $L/E$ yields the signed bound
$$
 -CT-n(B_1+B_2)\le zc-I$x$\le CT .
$$
The upper edge comes directly from $U\le A$. Above any rational prime $p\le\sqrt{x}$ there are at most $d_E/2$ ideals of residue degree at least two, by $\sum e_if_i=d_E$. Hence (B_1\le$d_E/2$\pi(\sqrt{x})). Since $B_2\log2\le D_E$ by original [M45155.w506087](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zilber-pink/src/P/M45155.lean#L99), the lower surcharge is at most
$$
 R_L$x$=\frac{d_L\pi(\sqrt{x})/2+D_L/\log 2}{\sqrt{x}(d_L\log x+D_L)} .
$$
In particular this is a weighted average of $\pi(\sqrt{x})/(2\sqrt{x}\log x)$ and $1/(\sqrt{x}\log 2)$, not their sum.

## Uniform cutoff and use in the witness step

If $x\ge3000$, then $\sqrt{x}>54$, $\log x>7$ (use $3000>2^{11}$), and $\log 2>69/100$. Counting the two residue classes coprime to 6, with the two exceptional primes 2 and 3, gives $\pi(y)\le y/3+2$ for $y\ge 3$. Thus the first weighted term is at most $(1/6+1/54)/7=5/189<1/37$, and the second at most $100/(54\cdot69)<1/37$.

For $2\le x\le3000$, the two cited M65353 bounds and M44572 put both nonnegative quantities $c$ and (I$x$/z) below $3d_L\sqrt{x}\log x/(2z)$. Their difference in absolute value is therefore at most that bound, not twice it. Since $C\ge3/2$, the small branch costs no surcharge either. This establishes the asserted target under exactly the original abelian proposition.

With $C=3/2$, the norm-witness comparison in [the preceding cutoff note](https://github.com/eliottcassidy2000/math/blob/e2818d2ddd31cce9f0fecc1ee9d8f9e85826710a/research/heraclitus-chebotarev-source-lesser-degree-prime-cutoff.md) can use $c_0=3/2+1/37$ in its lower error instead of 2. In its uniform scalar argument, this lets $u=\lambda T_0(\log T_0)^2$ work for sufficiently large $T_0=d_L+D_L+\log r+2$ for any $\lambda>4c_0=6+4/37$, instead of $\lambda>8$. Indeed, after division by $u^2$ the sole nonvanishing term on the comparison side is $4c_0(d_L/T_0)(\log u/\log T_0)^2/\lambda$; $d_L/T_0\le1$, and the ratio of logs tends to one uniformly. This is not a claim of optimal field-family bounds or new geometric descent.

The proof relies on the fixed-field incidence and on the signs of the counting losses. An abstract local-to-global construction retaining only the old absolute-error label would not retain this directed witness information.
