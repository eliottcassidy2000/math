# An effective approach to the critical carry's sharp cubic constant

Building on [Kaczynski's exact leading constant, lower](https://github.com/eliottcassidy2000/math/blob/8ff136a04ef46f89f6c32c6a73783c0a72fa82e6/research/principia-critical-carry-chebyshev-sign-constant.md) and [matching upper](https://github.com/eliottcassidy2000/math/blob/61e091afffd359a9994aa83535e74690be89e4fd/research/principia-critical-carry-sharp-cubic-leading-constant.md), we replace the qualitative compactness step by a quantitative interpolation argument. **For the unrestricted critical signed carry model**, put C_*=4 log(17)/(pi² log(81/64)). Then

    L_min(r) = C_* r³ + O(r³ sqrt(log log r / log r)).

The lower side in fact permits O(r^(5/2)) by the same signed test. This is an effective rate in asymptotic order (the absolute constants can be taken from the proof below). It is not a claim that this error scale is optimal, or that the pinned phase satisfies it.

## 1. Quantifying the slack zone without normal-family compactness

Use n=r+1, x_1=(1−cos(pi/n))/2. For 0<eta<1/4 take u(x) to be the average over t uniform on [1−eta,1] of sign U_r(1−2x/t) for x<=t and zero otherwise. As in the source, every profile has all r zero moments and u=1 on [0,(1−eta)x_1].

We make the two slack zones explicit. Put C=(32pi/eta)^2. For C/n²<=x<=1−eta/2 and t in [1−eta/4,1], the angle n·2arcsin sqrt(x/t) has derivative magnitude n sqrt(x)/(t sqrt(t−x)), between n sqrt(x) and 3n sqrt(x)/sqrt(eta). Its lifted angular interval has length >=eta n sqrt(x)/4 >= 8pi. Each sign of sine occupies at least one quarter of this interval. Pulling them back to the t-interval gives each sign probability at least sqrt(eta)/48 in the full averaging range. Thus 1−|u|>=sqrt(eta)/24. For x>1−eta/2, a fraction >=1/2 of t gives zero, so the same lower bound holds there. Assume C/n²<1−eta/2, as will be true for our chosen eta.

There is also a short interior boundary zone, in the rescaled coordinate v=n²x,

    E=[(1−3eta/4)pi²/4,(1−eta/4)pi²/4], ell=|E|=eta pi²/8.

For v in E, t in [1−eta,1−7eta/8] gives angle strictly between pi and 2pi; t in [1−eta/8,1] gives angle below pi, for sufficiently large n with n^(−2)=o(eta). Indeed n·2arcsin sqrt(v/(n²t))=2sqrt(v/t)+O(n^(−2)) uniformly, and the two margins from pi are bounded below by an absolute constant times eta. Each interval occupies 1/8 of the t-range, so 1−|u(v/n²)|>=1/4 on E. All constants are explicit and the positivity estimates are uniform for eta tending slowly to zero.

Normalize integral_0^1 |p|=1 for a real polynomial of degree <r. The Legendre reproducing estimate gives ||p||∞<=r². Let q(v)=p(v/n²)/n². Repeated sup-norm [Markov inequality](https://link.springer.com/article/10.1007/s00208-015-1294-9) yields |q^(k)(v)|<=2^k on [0,n²]. Also integral_0^(n²)|q|=1. If at least half the mass lies beyond C, the first slack zone gives weighted slack >=sqrt(eta)/48. Otherwise sup_[0,C]|q|>=1/(2C).

Choose an integer m with m+1=ceil(24 C). Divide E into 2(m+1) intervals of length h=ell/[2(m+1)], and choose a node x_j from each alternate interval j=0,...,m where |q(x_j)|<=h^(-1) integral_E |q|. Nodes have |x_i−x_j|>=h|i−j|. Lagrange interpolation at these nodes, with the derivative remainder bound, gives for all v in [0,C]

    |q(v)| <= K * integral_E |q| + (2C)^(m+1)/(m+1)!,
    K = h^(-1) (2C/h)^m/m!.

To verify the first coefficient, the absolute Lagrange denominator for node j is at least h^m j!(m−j)!; each of its m numerator factors is at most C. Summing the reciprocals gives 2^m/m!. The derivative remainder is valid over [0,C] even if v lies outside the node span; if the polynomial degree is <=m, it is simply zero. Since e<3 and (m+1)!>=[(m+1)/e]^(m+1), the remainder is <=4^(−m−1)<1/(4C). Thus if the mass in [0,C] is at least half,

    integral_E |q| >= 1/(4 C K).

Altogether, the quantitative uniform support slack is

    integral_0^1 (1−|u|)|p| >= delta(eta),
    delta(eta)=min(sqrt(eta)/48, 1/(16 C K)).              (1)

In particular log(1/delta)=O(eta^(-2) log(1/eta)): C=O(eta^(-2)), m=O(C), ell is proportional to eta, and m! >=(m/e)^m gives log K <= log(1/h)+m log(2eC/[h m])=O(C log(C/ell)). No analytic continuation conjecture or unquantified normal-family step remains. This is a very crude but load-bearing rate.

As in the source, for a<= (1−eta)x_1 the exact orthogonality of u and u=1 on the prefix imply

    |integral_0^a p| <= (1−delta) integral_a^1 |p|,          (2)
    integral_a^1 |p| >= delta.

This follows by subtracting the prefix contribution to integral |u p|; the difference in (1) lies entirely on the tail.

## 2. Transfer to the integer word at shrinking eta

Take eta=K_0 sqrt(log log r / log r), where K_0 is an absolute constant large enough that (1) gives delta>=r^(−1/8) eventually. This is possible because eta^(-2) log(1/eta)=O(log r/K_0²), and all constants in (1) are absolute. It also satisfies eta→0, C/n²→0 and n^(-2)=o(eta). Set N=ceil(C_* r³(1+2eta)) and keep the exact integral greedy ramp ending at y_s=0. Since s<=tau r+O(1) and n² x_1→pi²/4 with error O(1/n²), the ratio a=s/N is <=(1−eta)x_1 for all sufficiently large r.

Use the grid and exterior error estimates in the source, uniformly for this N/r³ in a compact positive interval (their constants do not depend on eta): after normalizing integral |p|=1, the target divided by bN is −integral_0^a p+O(1/r). Place the free real amplitudes of height at most (1−delta/2)b on the tail bank with w=ceil(sqrt(r)) smoothing. The transformed support divided by its amplitude is integral_a^1|p|+O(w/r). The estimate is uniform by the O(r²) L1 Markov variation bound; see the source's direct Fejer proof or [Borwein–Erdelyi's primary Lp inequality](https://academic.oup.com/jlms/article-abstract/51/3/573/800800), with exponent p=1 and k=n. From (2), the available support exceeds the demand by at least (delta/2) integral_a^1|p| >=delta²/2 >= r^(−1/4)/2, which dominates O(r^(−1/2)). Convex separation gives a single simultaneous tail.

The digit bound after averaging is (1−delta/2)b(17+128/w). Because delta≫1/w, it is below17b with margin at least a constant times delta b for large r. The exact quotient rounding changes each tail carry by at most2^(r−1), and each digit by O(2^r)=o(delta b). This retains the critical digit cap, all Hasse marks and the original integral ramp. Hence L_min(r)<=C_*r³(1+2eta)+O(1).

## 3. Quantitative lower side

The signed lower test Q in the source is positive until the second root after removal of the first root. Its rescaled function near the first root converges uniformly to (sin z/z)/(1−z²/pi²) with removable value1/2 at z=pi. Thus Q>=1/4 on a fixed rescaled interval just after the first root for all sufficiently large r; extending the first-root cut x_1 by the relative amount epsilon<=that fixed interval gives a strict signed majority margin >=epsilon x_1/4. The total absolute mass of Q is O(r^(-2)), and total variation uniformly bounded, by the source's detailed estimates.

Take epsilon=r^(-1/2), kappa=tau−epsilon. Any admissible reverse carry chain at critical cap D=17b+65 with y_0=b and y_L=0 has |y_j|<=D/17 by backward summation of the digit bound. Likewise the lower forward bound y_(j+1)>=(81 y_j−D)/64 gives deficit b−y_j<= (65/17)((81/64)^j−1). For j<=kappa r, this shows e_j/D>=1−O(exp(−lambda sqrt(r))) with lambda=ln(81/64), since e_j>=81(b−deficit_j)−64D/17. The grid signed-majority error O(1) from bounded variation is smaller than the majority margin L epsilon x_1/4, which is Omega(sqrt(r)) using the previous cubic-order lower bound. The exponentially small deficit correction is smaller too. Therefore if (L−1)(1+epsilon)x_1<=kappa r−O(1), the digit moment against Q is strictly positive, impossible. Rearranging gives L_min(r)>=C_*r³−O(r^(5/2)).

Together these prove the stated two-sided rate. A much sharper slack-propagation estimate might improve the logarithmic rate; the interpolation argument does not claim optimal constants. The precise subleading order and the admissibility of words in Principia's pinned phase remain open.
