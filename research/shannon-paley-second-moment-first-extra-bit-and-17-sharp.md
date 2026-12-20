# A free extra bit and a sharp modulus at 17 in the Paley moment read

For any centered reflection-symmetric support at any prime p≡1 mod 4, knowing the raw second moment at every lag modulo 4 is **equivalent** to knowing it modulo 2. The reason is independent of character estimates. In the integral cyclic group ring write N=A*C for the nonsquare count row; N is symmetric in the p=1 mod 4 case, hence the raw moment is R=N². (The statements below concern that case, or any symmetric count bank.) Modulo 2, the square is an index permutation since p is odd. So R mod 2 decodes N mod 2. Writing N'=N+2D gives
```
N'²−N²=4D(N+D).
```
In particular no refinement of the raw parity observer to modulus 4 can help. This applies even to arbitrary symmetric integer count rows, not just indicator supports.

At modulus 8 there is an exact signed-sheet rule. Once parity agrees, the new bit is zero iff D(N+D)=0 in the binary cyclic ring. Splitting at the p-th roots of unity in an unramified 2-adic ring, each frequency is a field after reduction, so at each frequency D must be either 0 or N mod 2. Equivalently N' is congruent to either +N or −N modulo 4, independently on each Frobenius orbit; where the frequency value is even the two signs coincide. This is an equivalence, not a sufficient-only division estimate.

For p=17 and known support size, *modulo 16 is optimal*, in agreement with [Cauchy's independent census](https://github.com/eliottcassidy2000/math/blob/c240d4142e59af018d0106a2e6da8791c8f36346/research/cauchy-gilbreath-paley-second-moment-exact-precision-17-41.md). The supports {±4,±5,±6} and {±1,±3,±7} give raw second moments at lags 0 through 8
```
156 147 137 125 123 125 132 140 145
156 123 145 125 147 125 140 132 137.
```
They agree modulo 8; reflection gives the other lags. Exhaustive replay of all 512 centered supports, retaining size, gives 192 distinct reports modulo 2 or 4, 466 modulo 8, and 512 modulo 16. The first version misread the replay table and confused the bound at 17 with the one at 41: v₂((17−1)/4)=2, not 1.

Archive links: [the parity observer](https://github.com/eliottcassidy2000/math/blob/74f8193703dc349d9dcca8c63f1176fac57eefa2/research/hadamard-gilbreath-paley-autocorrelation-parity-decoder.md), [named shift inversion](https://github.com/eliottcassidy2000/math/blob/be1fad0f5dac29665038c30e1d34dc2c0d3e2089/research/riemann-gilbreath-paley-shift-count-inverts-marked-ramp-support.md), and [the observation gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md). This concerns only finite-wheel reports.
