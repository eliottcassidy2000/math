# Large-mass leakage: exact moment delay at every odd prime-power clock

The [primitive-prime injectivity theorem](https://github.com/eliottcassidy2000/math/blob/60d2df1b017da20c4c55a87901a3ad42e170026c/research/arithmetic-tensor-one-outlier-cyclotomic-injectivity.md) proves exact scalar separation of every nontrivial ± character profile at any mass m≥3. Here is a more geometric, quantitative companion at large m: exactly how many orders can two masks agree before splitting?

Let N=p^e, p odd, ζ primitive Nth root, t=m−1>1. Let c_k be the difference of two folded integer masks for 1≤k≤(N−1)/2, not all zero. The signed scalar leakage difference has convergent expansion
    L_c(t) = Σ_{j≥1} (−1)^(j+1) S_j /(j t^j),
    S_j = Σ_k c_k [1−cos(2πjk/N)].
Let f:Z/N→Z be the marked even extension f(±k)=c_k, f(0)=−2Σ_k c_k. Then Σ f=0 and S_j=−f̂(j)/2. Here f(0) is not a free regulator; it is the normalization needed to compare the two actual masks.

## Complete first-nonzero-order law
The Galois action on ζ shows S_j vanishes iff S_(p^s) vanishes when v_p(j)=s<e. The Fourier support cannot consist only of zero frequency unless f=0, excluded. Thus the first nonzero order is exactly p^s for some 0≤s≤e−1. In particular any prime clock has degree-one separation, whereas the sharp maximum for integer profiles at p^e is p^(e−1), not linear N or a generic dimension count.

Moreover the first s levels vanish exactly when f is periodic with period p^(e−s): its Fourier support lies in multiples of p^s, and Fourier inversion gives precisely that periodicity. This is a structural dictionary between a high-order analytic collision and an integral periodic fiber, not simply a bound on norms.

For unrestricted integer profiles sharpness follows by lifting to Z/N an even nonzero mean-zero function on C_p, e.g. f(0 mod p)=p−1 and f(nonzero mod p)=−1. Its Fourier support has first order p^(e−1), and f(0) agrees with the required center normalization automatically.

## Binary masks: the special p=3 transition
For two binary folded masks c_k∈{−1,0,1}. For p≥5, choose distinct unoriented residues ±a,±b on C_p, set f=+1 on the first pair, −1 on the second, zero elsewhere, and lift periodically. It is even and mean zero and f(0)=0; the first nonzero order is p^(e−1). Thus the integer maximum remains attainable with only binary readings.

For p=3,e≥2, the largest delay p^(e−1) would make f periodic mod3. Because a nonzero multiple of3 exists, f(0) would then be −1,0,or1; as it is even it must be0. Evenness gives f(1)=f(2); mean zero forces both zero, contradiction. Hence binary masks split by order 3^(e−2). This bound is attained by lifting an even mean-zero pattern from C9, +1 on ±1, −1 on ±2, zero elsewhere. Its primitive Fourier coefficient is nonzero (otherwise it would already be periodic mod3). For e=1 the one nontrivial pair splits at first order.

In summary the exact maximal first nonzero Taylor order between distinct *binary half-system masks* is
    p^(e−1) for p≥5;
    3^(max(e−2,0)) for p=3.
This is a sharp difference between the ternary and larger-prime clocks, not an asymptotic equality of unrelated numbers.

## Explicit large-mass separation
Let k=p^s be the first nonzero term, C=Σ|c_k|>0. Truncating the convergent logarithm series,
    |tail|≤ 2C/[(k+1)t^k(t−1)].
The leading term is |S_k|/(k t^k). Also 2S_k is a nonzero algebraic integer in the real cyclotomic field of order p^(e−s); its conjugates have magnitude≤4C, so its norm gives
    |S_k| ≥ (1/2)(4C)^−(φ(p^(e−s))/2−1).
Hence when t−1>4Ck/[(k+1)|S_k|], the tail is less than half the leading term and |L_c(t)|≥|S_k|/(2k t^k). This is a usable explicit separation criterion (though often very conservative), unlike exact equality alone. It also clarifies why large mass can make a high-order profile look invisible while retaining exact information.

The same marked Fourier profile appears at all orders; no independent norm choice or averaging of different lifts enters. For comparison with the absolute-shtuka effort, the number of invisible orders can be read as an exact conductor-like periodic quotient in this finite model; this does not produce the required arithmetic global height bound.
