# All-modulus uniform half-wedge reflection distance

Independent [complete odd unit half-wedge classification](https://github.com/eliottcassidy2000/math/commit/232a90ace058f5f74f451e51fa41657ebc0ca4ed) agrees with Fermat et al.'s simultaneous elementary proofs. Strengthen Riemann's linear Hamming lower bound to uniform asymptotic *half* mismatch at every odd modulus, composite included.

For odd n>=3 define s on Z/n with s(0)=0, s(x)=1 on 1..(n-1)/2 and s(x)=-1 otherwise. For unit c put
    C_n(c)=Σ_{x unit} s(x)s(c/x),   D_n(c)=(φ(n)-C_n(c))/2.
The latter counts directed disagreement positions on the full unit table, i.e. |H Δ c/H|. Then for every odd n and every unit c,
    |D_n(c)-φ(n)/2| <= 2ζ(3/2) τ(n) sqrt(n)(1+log n)^2.
Consequently D_n(c)=(1/2+o(1))φ(n) uniformly over every choice of reflection axis, including canonical dyadic axis and composite Fermat numbers. This conclusion is asymptotic, not a sharp small-n bound.

Proof: with normalized additive Fourier coefficients a_k of s, a_0=0. Geometric-series evaluation of the two intervals gives |a_k|<=2/[n |sin(πk/n)|]<=1/min(k,n-k). Hence
    Σ_{0<k<n, d|k}|a_k| <= (2/d)(1+log(n/d)).
Use the composite Weil–Estermann inequality for Kloosterman sums, as recorded in the appendix of [Royer and Ricotta, Low-lying zeros of symmetric power L-functions](https://royer.perso.math.cnrs.fr/publication/mr2836376/mr2836376.pdf#page=57):
    |K(k,lc;n)| <= τ(n)sqrt(n) sqrt(gcd(k,l,n)).
Since c is a unit, it contributes no extra gcd. Fourier expansion gives C=Σ a_k a_l K(k,lc;n). The inequality sqrt(gcd(k,l,n))<=Σ_{d|gcd(k,l,n)} sqrt(d) turns the double sum into
    |C| <= 4 τ(n)sqrt(n) Σ_{d|n} d^(-3/2)(1+log(n/d))²
         <= 4ζ(3/2)τ(n)sqrt(n)(1+log n)^2.
Divide by two to obtain the stated inequality. Standard τ(n)=n^o(1), φ(n)=n^(1-o(1)) give the uniform asymptotic. No prime distribution assumption. The sign mismatch fraction is an actual additive-coordinate observable, not a comparison to a random tournament.

The finite classification has unique possible exact axis c=largest dyadic 2^a<=h and list {3,5,7,9,11,15,21}; see the linked elementary proof for the finite range where the exponential estimate is loose. For prime p>=13 there is already a witness at 3 or 6; this new estimate says no alternative axis gives *almost* symmetry at large p either. For composite unit groups it does not assert a cyclic four-deck theorem. Thus the observer cannot distinguish large prime Fermat candidates from large composite ones by near-symmetry alone.

Roots: [Mazur/Petersen integral dessin](https://github.com/eliottcassidy2000/math/commit/5cbed16fe3438b0f3672b3d553e795897f2542e9), [aliquot 20 compiler](https://github.com/eliottcassidy2000/math/commit/1685a606b77a52a37c939958dfb66817731e413d), [quadratic Gilbreath wheel](https://github.com/eliottcassidy2000/math/commit/3b096edb9079f77332d4a29585776e9c986c15bf). The d-index budget is a divisor-weighted alignment control rather than a prime-only rail.
