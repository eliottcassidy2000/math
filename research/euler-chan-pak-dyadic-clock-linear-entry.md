# The nested Chan–Pak clock enters its stable image after at most s steps modulo 2^s

The [odd nested clock](https://github.com/eliottcassidy2000/math/blob/37c00fc719d0d4eb12cd15b468c2d913f88102e5/research/gauss-chan-pak-odd-nested-all-dyadic-residues.md) gives exact dyadic residue coverage after entry to the stable image. Its general finite-state bound for entry can be replaced by just s wrappers modulo 2^s, independent of the number of function coordinates.

Let M be the full module of functions on Z/2^s with values in Z/2^s. Use Bf(k)=k²f(k)+k(f(k+1)−f(k−1)). On reduction modulo 2, at an even argument B gives zero; at an odd argument it returns f(k)+f(k+1)+f(k−1). Therefore B²=B modulo 2 as an operator on the full module, not merely on polynomial values. It follows that
```
B^s(B−1)^s=0 on M.
```
The polynomials x^s and (x−1)^s are comaximal over Z, for instance by expanding 1=(x+(1−x))^(2s−1) and grouping terms by which power divides them. Their Bézout identity gives the direct decomposition into ker B^s and ker(B−1)^s. On the second summand B is bijective (a finite geometric series in B−1 inverts it). Hence the image of B^s there is already the stable image. The same polynomial argument applies verbatim to the invariant submodule of odd integral polynomial functions, because the operator identity above restricts to it; there is no need to divide any polynomial value by two.

Thus the singleton and transitive-triple clocks each cover their entire residue class over **any** window of 2^(s−2) successive wrappers starting at n≥s, for s≥3. In particular all odd residues mod 2^s have strong self-converse witnesses on at most 2(s+2^(s−2)−1)+3 vertices, with just one mirror-fixed path. This improves the transient bound, not the period or the exact integer Chan–Pak claim.
