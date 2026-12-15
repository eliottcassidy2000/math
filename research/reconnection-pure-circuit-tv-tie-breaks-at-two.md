# The one-packet TV tie breaks at two packets

Use the [pure XOR circuit urn](https://github.com/eliottcassidy2000/math/blob/a3f86c5b54e5fcc719b5e3ac84372fa840a7b65e/research/reconnection-rotating-binary-circuit-exact-tv.md) or any fresh packet whose likelihood ratio under its null is 1+rho Y, where Y is a fair parity sign and 0<rho<=1. Run independent packets, resetting the urn between packets. Suppose every coordinate independently survives with probability a and put s=a^r for r coordinates.

With flagged erasure, a packet supplies the full parity experiment with probability s and otherwise supplies no signal (all proper marginals agree). With quiet independent replacement from the fair null, each packet has likelihood ratio 1+s*rho Y. The two single-packet TVs coincide at s*rho/2.

For m independent packets write V_j(b) for the TV between j fair coins and j coins with success chance (1+b)/2. The exact two experiments have distances
`TV_flagged = E[V_N(rho)],  N~Bin(m,s);   TV_quiet = V_m(s*rho)`.
This is finite and follows by conditioning on the mask in the flagged case. The corresponding sufficient statistics are surviving packet count plus parity count, or parity count alone. Since V_1(b)=b/2 and V_2(b)=b/2+b²/4, at m=2 the exact strict gap is
`TV_flagged - TV_quiet = s(1-s)rho/2`.
Thus the one-packet tie does not tensorize. The quiet experiment can always be simulated from the flagged one by filling the reported erasures from the null, so it never wins at any m.

For rho tending to zero this prices the first detectable repeated-packet scale. If m*s*rho² tends to v in (0,infinity), flagged TV tends to 2 Phi(sqrt(v)/2)-1. If m*s²*rho² tends to w in (0,infinity), quiet TV tends to 2 Phi(sqrt(w)/2)-1. Proof: expand sum log(1+bY) under the null, whose mean and variance are -j*b²/2+o(1) and j*b²+o(1); the CLT then gives the claimed normal log-likelihood. In the flagged case N/(ms) tends to 1 in probability because ms tends to infinity. The TV formula also follows from the bounded identity TV=E_null[(1-likelihood)_+]. If the corresponding scaled variance tends to zero, the chi-square bound conditional on the mask, or its exact mixture, gives TV tending to zero. These are independent fresh packets, not consecutive subblocks served by a single reinforced urn.

With retention one half on each coordinate the flagged experiment therefore changes the repeated-packet sample size by a factor 2^r relative to quiet replacement at equivalent local power, even though one-packet TV is identical.
