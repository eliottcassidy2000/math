# 208: Exact noisy Fourier norm of tournament triangle parity and its odd/even threshold

Source [intro.tex](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000208-polynomial-fourier-growth/tex/intro.tex) and mass discussion reread, earlier full mathematical reading. It studies the noisy Fourier l1 norm and Boolean radius of polynomials. Apply the exact cut spectral law of our preceding 199 investigation to isolate the noisy-radius scale of this symmetric quadratic family, much larger than the worst-case quadratic radius.

Let f_n=(-1)^(cyclic triangle parity) on labeled n-vertex tournaments. As proved in [session 199](https://github.com/eliottcassidy2000/math/commit/f12896612bf1e3a91e1d02001d99cde842eafe5e), every nonzero Walsh coefficient has magnitude 2^(-r/2), with r=n-1 for odd n, n-2 for even n. The support is all cuts for odd n and cuts with even shores for even n. Therefore its exact weighted Fourier l1 norm is
N_n(rho)=2^(r/2) E rho^[K(n-K)],
where K~Bin(n,1/2), conditioned even for even n. Indeed a uniform shore gives a uniform cut after identifying complementary shores, with exactly two preimages; the same holds under even parity. For n>=3 it has a unique radius rho_n in (0,1) solving N_n(rho_n)=1.

Write rho=exp(-c/n), and Z_n=(K-n/2)/sqrt(n). Then
N_n(exp(-c/n))=2^(r/2) exp(-cn/4) E exp(c Z_n²).
For 0<=c<2, the ordinary central limit theorem gives Z_n -> N(0,1/4), and the moment converges to (1-c/2)^(-1/2). In the conditioned case couple the first n-1 independent bits to the ordinary binomial, choosing the last bit to enforce even parity rather than independently; the coupling changes K by at most one, so the same normal limit holds. For both distributions uniform integrability follows from the binomial tail bound Pr(|Z_n|>=u)<=2 exp(-2u²), multiplied by at most two after conditioning on parity. Hence convergence also holds along varying c_n in compact subsets of [0,2), by domination with a slightly larger exponent still <2.

The critical leading constant is c*=2 ln 2<2, since for fixed c near it the leading log norm is n[(ln2)/2-c/4]+O(1). More precisely if h=n-r is the parity defect (1 for odd n, 2 for even n), then
-n ln rho_n = 2 ln2 + beta_h/n + o(1/n),
beta_h = -2 h ln2 -2 ln(1-ln2).

Proof: at c=c*+b/n, the log norm tends to -h ln2/2-b/4-ln(1-ln2)/2. Test b=beta_h±epsilon and use strict monotonicity of the norm. Thus the root is squeezed exactly as stated. The correction beta_1 is positive and beta_2 negative. At the uncorrected taper rho=2^(-2/n), odd tournaments have limiting norm 1/sqrt(2(1-ln2))>1; even tournaments have 1/[2sqrt(1-ln2)]<1. The parity-dependent two missing Fourier ranks are sufficient to cross the norm-one barrier. The leading c* itself is not affected.

This is not a sharper universal radius theorem for all quadratic polynomials: the most difficult quadratics have fixed radius sqrt(2)-1, whereas this highly symmetric family has radius tending to 1. The distinction also separates l1 spectral radius from l2 noise stability: the earlier parity law at bit reversal c/n² tends to exp(-c/2); the l1 norm barrier is at noise on the scale n^-1.

Three archive roots: [tournament triangle parity spectral cut](https://github.com/eliottcassidy2000/math/blob/main/research/kaczynski-tournament-triangle-parity-spectral-cut-read-packing.md), [Petersen torsion seam](https://github.com/eliottcassidy2000/math/blob/main/research/m05-petersen-tournament-seam-code-and-seven-point-torsion-repair.md), [dyadic density transfer](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/binary-size-transfer-and-logarithmic-density-drop.md). Peer Hardy's constant-restriction matching law identifies the actual missing parity rank; here that small rank difference controls the sign of a whole-family asymptotic threshold correction.
