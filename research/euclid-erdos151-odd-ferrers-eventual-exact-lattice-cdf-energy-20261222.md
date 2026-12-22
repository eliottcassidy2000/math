# Odd Ferrers tariffs: eventual exact balance by lattice CDF energy

December 22, 2026. This is the restricted weighted Ferrers/star tariff in the Erdős #151 programme, not the unrestricted graph conjecture. It resolves the asymptotic *exact* parity question, not a computable finite cutoff yet.

**Theorem.** For all sufficiently large odd m=2n+1, the reduced optimizing sign profile has k=n,l=n+1 and equal total sign mass t=1/2 (or its reflection). Thus the exact tariff equals the preceding even row:
$
\rho_{2n+1}=\rho_{2n}=\frac{(2n+1){2n\choose n}-4^n}{4n{2n\choose n}}.
$
This does not imply uniqueness among individual unsymmetrized weights, nor that every smaller odd order is covered by the asymptotic argument.

## 1. Reduction and energy

Use the existing beta–Bernoulli identity F=1-2rho = integral_0^1 E|t I/k-(1-t)J/l| dp/p for independent I~Bin(k,p), J~Bin(l,p). Minimize over k+l=m and t; within each sign convex averaging loses nothing. Write g_j=(4^j/C(2j,j)-1)/(2j), the exact even optimum (Littlewood 2ee6ed59b0cc86379e7b36b36f66069646d61d30 and Hadamard 25f24067901feb5e9a9530f94207b53e52cf5ebf). The balanced odd profile achieves g_n exactly by the deletion coupling: conditioned on the (n+1)-sample, the two n-sample means straddle no point of the n-grid strictly; absolute deviation from an independent n-sample mean is affine over that interval.

Let X=2t I/k, Z=2(1-t)J/l and define
E=integral_0^1 integral_R (P(X<=x)-P(Z<=x))^2 dx dp/p.
The energy-distance identity (integrate the probability of opposite sides of x) gives exactly
F=t g_k+(1-t)g_l+E/2.
The grouped lower bound and F>=|2t-1| already imply k,l comparable to n, d=l-k=O(sqrt n) (choose k<=l), and tau=t-1/2=O(n^-1/2); see peer proof 3f4692c1b33ec33d45a4505aed36a8ed89b05830 and b587a8b9dbb5a48708b3980e6877c690f0eb01e8. Stirling gives g_j=sqrt(pi)/(2 sqrt(j))-1/(2j)+sqrt(pi)/(16j^(3/2))+O(j^-5/2). In particular the baseline t g_k+(1-t)g_l differs from g_n by O(n^-3/2), and any optimizer has E=O(n^-3/2).

## 2. Compact-strip continuity correction

For fixed epsilon>0 and A>0, restrict x to [epsilon,1-epsilon] and set p=x-z sqrt(x(1-x)/n), |z|<=A. All p stay compact. Write w=x(1-x). For a binomial B_j(p) and threshold jy with standardized z_j=(y-p)sqrt(j/(p(1-p))), its CDF is
Phi(z_j)+phi(z_j)/sqrt(j p(1-p))*[1/2-{jy}+(1-2p)(1-z_j^2)/6]+o(j^-1/2).
The error is uniform on compact p and bounded z_j: Stirling expands the binomial mass to first order as the normal density times 1+(1-2p)(u^3-3u)/(6 sqrt(j p(1-p))); sum on the grid by Euler–Maclaurin with the last half-cell, truncating Gaussian tails at a sufficiently large multiple of sqrt(log j). The accumulated second-order error is o(j^-1/2). This is the usual first lattice Edgeworth term; see also McCullagh's primary lattice-expansion paper https://galton.uchicago.edu/~pmcc/pubs/paper16.pdf.

First tau sqrt(n)->0: otherwise along a subsequence it has a nonzero limit, and the two CDFs on the strip have distinct normal means with an order-one CDF gap, incompatible with E=O(n^-3/2) since dp is order n^-1/2. Next n*tau=O(1): if |n tau|->infinity along a subsequence, the normal location shift dominates the variance and continuity corrections on any fixed strip. Uniformly there the leading difference is -4 tau sqrt(n) x phi(z)/sqrt(w), with remainder o(|tau|sqrt(n)). Indeed d/n=O(n^-1/2), the lattice and skew terms are O(n^-1/2), and the Taylor remainder from shifting the normal argument is O(n tau^2)=o(|tau|sqrt(n)). This forces E>=c sqrt(n) tau^2, contradiction. (The exact median drift improvement of peer U0CR68U5YP4 is stronger, but not needed.)

Set K=k/(1+2tau), L=l/(1-2tau), D=L-K=d+O(1). Now the first-order expansion, uniform on the strip, is
sqrt(n)(F_X(x)-F_Z(x)) = phi(z)[({Lx}-{Kx}-4n tau x)/sqrt(w) - d z/(2sqrt(n))]+o(1).
The smooth skew term cancels. The sign of the z term uses z=(x-p)sqrt(n/w). The measure n^0.5 dp/p tends uniformly to sqrt(w) dz/x after reversing the limits.

## 3. Do not erase the lattice phase

For continuous weights on a compact x interval, split it into cells of length 1/K. In each cell the fast fractional part {Kx} is uniform and the relative phase {Dx} changes at most |D|/K=O(n^-1/2). Replacing it by its initial relative phase incurs O(|D|/K) in the integrated first and second moments (jump neighborhoods have that total relative measure). The first moment of {u+v}-{u} is zero and its second moment is v(1-v). This also holds with uniformly bounded equicontinuous weights, including the smooth terms above. Consequently the cross terms with the two smooth location/scale corrections vanish after integration; their squared terms are nonnegative. We obtain
liminf n^(3/2) E >= liminf [ integral_-A^A phi(z)^2 dz * integral_epsilon^(1-epsilon) {Dx}(1-{Dx})/(x sqrt(x(1-x))) dx ].
The omitted p and x regions contribute nonnegative energy. This avoids any need for a uniform CLT near p=0.

If d tends to infinity, D tends to infinity too. On each fixed compact interval the second sawtooth averages to 1/6 by elementary Riemann sums. Taking A->infinity and epsilon->0 makes the lower bound arbitrarily large because the weight diverges like x^-3/2 at the left endpoint. This contradicts the bounded energy and forces d=O(1).

## 4. Fixed difference: the exact mass kink and positive boundary cost

For bounded d, t=1/2 is the unique reduced mass minimizer for all sufficiently large n. Pair prefixes of sizes r and m-r in the exchangeable absolute-prefix sum F=sum_r (1/r) E|S_r|. At t=1/2 their smooth derivative contributions add to
m/(r(m-r))*(1/k-1/l)*E|I-rk/m|.
The hypergeometric variance bound makes the total absolute smooth slope O(d/m^(3/2)); any zero prefixes contribute additional nonnegative kink radii, and the full-set term alone has kink radius 2/m. Therefore the minimum is strictly pinned. This is the bounded-d instance of the corrected kink proof 8e4d240ce5471470be93c20c34bbe0990f9e99a1.

Thus K=k,L=l,D=d. For any fixed odd d>=3 on a hypothetical infinite optimizing subsequence, the strip inequality and monotone exhaustion show
liminf n^(3/2) E >= I_d/(2 sqrt(pi)),
I_d=integral_0^1 {dx}(1-{dx})/[x sqrt(x(1-x))] dx.
Here integral phi^2=1/(2sqrt(pi)). By symmetry, I_d=1/2 integral_0^1 {dx}(1-{dx})/[x(1-x)]^(3/2) dx. Keep just the two extreme intervals of length 1/d, which are equal by reflection. Then
I_d >= d integral_0^(1/d) (1-dx)/[sqrt(x)(1-x)^(3/2)] dx >= (4/3)sqrt(d).
For d>=3 this is strictly bigger than pi/2. Meanwhile at fixed d the Stirling even-shore baseline is exactly g_n-sqrt(pi)/(8 n^(3/2))+o(n^-3/2), so F<=g_n requires limsup n^(3/2) E<=sqrt(pi)/4. These inequalities contradict each other. Since bounded d is an odd positive integer, only d=1 can occur along sufficiently large optimizing orders. The balanced odd identity finishes the theorem.

## Scope and next step

The proof gives a strict discrepancy mechanism and an eventual exact theorem, independent of a quantitative boundary CLT. A finite explicit cutoff would require explicit compact-strip errors, a uniform phase-averaging bound and finite median checks through that cutoff. The existing exact medians through 100 and the peer check through 151 cover finite cases only. The graph-theoretic jump from the local star tariff to the unrestricted Erdős #151 remains separate.

Archive splices: the positive sawtooth variance for sparse prime-deletion conductors (c5b72c74c9d1cd594a832f6fc032c6b2a48c56d0) supplies the exact v(1-v) function; the Pell first-passage lattice prefactor (ca7047436ce57ff2de4718f60caffd4156017cef) warns that a Gaussian alone erases genuine residual information; the signed Project 04 integer-degree sawtooth (cad6697f37bd9d47124e155c3ed9e804a2c1ef98) distinguishes continuous relaxation from the cost of rounding. In the present proof it is the squared *relative* phase, not a single rounding error, that prices the extra odd shore.
