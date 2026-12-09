# A finite modular closing test for square-sum endpoint families

This uses [Gauss's finite-mode lemma](slack_seminar_square_sum_linear_rotation_core_20261209.md) to turn linearly large marked endpoint packets into a finite congruence test. Standard square major-arc background: [Rice, Two Theorems of Sárközy](https://alexricemath.com/wp-content/uploads/2013/06/DoubleSarkozy.pdf#page=8).

For every η>0 one can fix an integer M and then, for large N, approximate the square-sum edge count between *every pair* A,B⊂[1,N] by
[
E(A,B)=sum_{ain A,bin B}rac{r_M(a+b)}{2sqrt{a+b}}+O_{m abs}(etasqrt{N|A||B|}),
]
where r_M(s) counts roots of t²=s mod M. The count is ordered; omitting loops costs O(√N), which can be absorbed for linear-size packets.

In particular, fix δ,α>0. There is one fixed modulus M=M(δ,α) such that if |A|,|B|≥δN and **just A** has at least α|A|/M in every class, there is a nonloop edge A–B. No equidistribution of B or joint equidistribution in real intervals is required. More generally, define the observed score
[
S_M(A,B)=sum_{i,jmod M}r_M(i+j)|A_i||B_j|.
]
The positive support of the weighted term gives at least (S_M/(2sqrt{2N})). Thus if two endpoint packets have no edge, (S_M/(|A||B|)) can be forced arbitrarily small by selecting M in advance from their density bound and the desired tolerance. This is useful only when the pairs selected from the two packets are admissible path-closing pairs; it does not assert they are or that actual rotation packets are residue-balanced.

## Uniform convolution estimate

Use a cyclic group of order X between 4N and 4N+M divisible by M, avoiding wrap for sums a+b. Let K(s) be the square indicator up to 2N and W(s)=1/(2√s) for 1≤s≤2N and zero elsewhere.

Gauss's inverse quadratic bound says Fourier modes of K exceeding η√N must be within O_η(1/N) of rationals whose denominators are bounded by Q_η. Make M divisible by every such denominator. Write r_M as a finite Fourier series with coefficients c_j=M⁻¹∑_{v mod M} exp(−2πijv²/M), all of modulus ≤1. At frequency ξ outside the B/N-neighborhoods of all j/M, the Fourier transform of r_M W has absolute bound O(M√(N/B)). Indeed, |Ŵ(θ)|≪||θ||^(−1/2) follows by splitting at 1/||θ|| and doing summation by parts on the tail. Choose B after choosing M so this is ≤η√N and so all modes of K exceeding η√N are included.

Near j/M, write ξ=j/M+β with |β|≤B/N. Splitting root s into classes mod M and replacing each progression by its integral gives K̂(ξ)=c_j∫₀^√(2N) exp(−2πiβ x²)dx+O_{M,B}(1); bound the Riemann-sum error by the total variation on the root interval. For (r_M W)^ the matching j-mode gives the same integral after x² substitution, with O_B(1) discretization error (split off [0,1] and bound variation on [1,2N]). All nonmatching modes have O_M(1) contribution by the Ŵ bound. Thus sup |K̂−(r_M W)^|≪η√N for large N. Fourier Cauchy–Schwarz proves the estimate.

For the one-balanced-packet corollary, ∑_i r_M(i+j)=M for each j, so S_M≥α|A||B|. Take η sufficiently small compared with αδ.
