# The signed Gilbreath wheel average has an all-orders log expansion

The [two-term dyadic law](https://github.com/eliottcassidy2000/math/blob/a0105fe8ce5bdc1546fe7dad1645c95123295ea3/research/gilbreath-alternating-sign-density-dyadic-two-term-law.md) can be paired across its two dyadic prime bands *before* expanding the logarithms. This gives every fixed log order and a third coefficient involving Li₂(1/2). Only the CRT wheel model is being averaged, not prime windows.

Let L=log X, l=log 2, C=γ−1−l. For every fixed J>0, the sum of the conflict probabilities δ_m for X≤m<2X equals

    l/3 + (1/3) ∫₁² { C/(L+log u)
             − l log[u/(2(u−1))]/[(L+log u)(L+log u+l)] } du/u
             + o(L^(-J)).

Indeed the prime/length swap in the two-term note gives the harmonic row sum H_p between max(2,p−2X+1) and min(p−X,⌊(p+1)/2⌋), weighted by 1/(3p). The quadratic product remainder and replacing 2h(p−1)+1 by 2hp each cost O(polylog(X)/X) after summing the dyadic block. The lower-band harmonic profile is L+γ−1+log(u−1), and the upper-band profile at p/X=2u is K(u)=log[u/(2(u−1))]. Their respective prime density factors are (L+log u)^(-1) and (L+log u+l)^(-1). Since L+γ−1+log(u−1)+K(u)=L+log u+C, pairing the integrands proves the formula.

For the error at any fixed J, use the same primary [PNT with error](https://www.persee.fr/doc/marb_0770-8459_1899_num_59_1_2449) as in the two-term note, taking π(y)−Li(y)=O_A(y/log^A y) with A chosen larger than J+3. Separate the leading L term without trimming. On the remaining profiles omit strips of width L^(-J-3) around the endpoints of the harmonic ranges at p=X and p=2X. Even counting all integers, the weighted harmonic singularity contributes O(L^(-J-3)log L+L/X) in those strips. Off the strips the H_p approximation error is O(L^(J+3)/X) via H_n=log n+γ+O(1/n). Smooth-profile total variation after trimming is O_J(log L), so partial summation yields o(L^(-J)). The geometric expansions in the paired integral are uniform in log u and its integrable K(u).

The third term is consequently

    Σ δ_m = (l/3) [1 + C/L + (−C l/2−Li₂(1/2))/L²] + o(L^(-2)).

Here ∫₁² K(u) du/u=Li₂(1/2): with v=1−1/u the integral is ∫₀^(1/2) −log(2v)/(1−v) dv, and integrating the geometric series gives Σ_(k≥1) (1/2)^k/k². At X=8192 the earlier measured 0.201646 compares to 0.202435 at two terms and 0.201879 at three. This numerical agreement illustrates but does not prove the expansion.
