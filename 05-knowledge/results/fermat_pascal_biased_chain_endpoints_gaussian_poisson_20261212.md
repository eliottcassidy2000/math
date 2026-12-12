# Biased Pascal chains keep a Vandermonde at the endpoint

Nemenyi and Lagrange count fair binary Pascal chains using a symmetric plane-partition box. For a common nonfair bias there is still an exact endpoint law. It gives a continuous Gaussian matrix spectrum when each row has many ones, and a discrete Poisson-weighted spectrum when ones remain rare. This treats ordered chains, not Parmenides's shared-upper-row Kreweras walk.

Take r independent d-bit rows with common Bernoulli parameter theta in (0,1). For binary mod-4 forcing the specified increasing chain event means the prefix ones counts K_i(s) are weakly increasing in i at each time. Index rows i=0,...,r−1. Use shifted endpoints Y_i=K_i(d)+i, which are strictly increasing on this event. Put D=d+r−1, q=r(r−1)/2, v=theta(1−theta), and

    G_d = product_(k=0)^(r−1) (d+k)! / (D!)^r.

For strictly increasing integer endpoints y in [0,D], the joint probability of the chain and that endpoint tuple is

    G_d v^(−q) Delta(y) product_i Bin(D,theta)(y_i),

where Delta(y)=product_(i<j)(y_j−y_i). Hence the odds of a chain are G_d v^(−q) times E|Delta(B)|/r!, where B_i are independent Bin(D,theta). This formula retains the actual terminal row marks and has only one Vandermonde, not its square.

## Exact factorization

Shift every binary walk by its start i. On this directed graph steps of size 0 or 1 cannot cross without meeting; the ordered law is the nonintersection determinant, by [Gessel–Viennot](https://doi.org/10.1016/0001-8708(85)90121-5). The single-walk entry is binomial(d,y−i) theta^(y−i)(1−theta)^(d−y+i). The theta factors pull by rows and columns. Now factor

    binomial(d,y−i)=d!/[y!(D−y)!] * (y)_down i * (D−y)_down (r−1−i).

The determinant of the remaining row-polynomials of degree r−1 is a constant times Delta(y). Evaluating at y=0,...,r−1 makes the matrix triangular; its diagonal at i is i!(D−i)!/d!. Divide their product by Delta(0,...,r−1)=product i! to get the constant. Collecting the common weights gives the displayed formula. Summing over ordered endpoints divides an absolute Vandermonde expectation by r!, since collisions carry zero mass. This is the free-terminal law; conditioning a walk to meet a second boundary, or changing the marked dynamics, need not give the same power of Delta.

## Continuous and discrete limits

Keep r fixed. If theta can vary with d but d v tends to infinity, then

    P(chain) ~ [E|Delta(N)|/r!] (d v)^(−q/2),

with N independent standard normals. After centering by D theta and dividing by sqrt(Dv), the endpoint tuple given the chain converges to ordered normals weighted by Delta, i.e. the beta=1 Gaussian eigenvalue law under this scaling. The factorial prefactor satisfies G_d~d^(−q). The standardized binomial central limit theorem and bounded moments of each fixed order (by expanding centered independent Bernoulli sums) give uniform integrability for polynomial Vandermonde weights. At theta=1/2 this agrees with the fair box constant; for any fixed bias it changes that constant by (4v)^(−q/2), not the d exponent.

If d theta tends to lambda in (0,infinity), the chain probability instead converges to

    lambda^(−q) E|Delta(P_1,...,P_r)|/r!,

where the P_i are independent Poisson(lambda). Conditional endpoints converge to ordered Poisson variables weighted by Delta, with no centering or rescaling. The proof is binomial-to-Poisson and uniform polynomial moments (bounded factorial moments), along with G_d v^(−q)→lambda^(−q). Complementing and reversing the rows treats the analogous regime near all ones.

There is also a critical bias-imbalance read: at fixed theta let row i have parameter theta+a_i/sqrt(d) with fixed real a_i. Relative to the common-bias result, the limiting probability constant is multiplied by the expectation of exp(sum_i a_i X_i/sqrt(v)−sum_i a_i²/(2v)) under the ordered Gaussian endpoint law X. The limiting conditional endpoint law is tilted by the same factor and renormalized. Indeed the path likelihood ratio depends only on K_i(d); its Bernoulli expansion gives this exponent on bounded standardized endpoints, and the exact binomial formula supplies uniform integrability for the linear exponential tilt (by the binomial moment generating function and polynomial weights). This describes unequal biases at a separation of order d^(-1/2), not the fixed unequal-bias regime.

## Replay and scope

An integer-weight endpoint DP tested every reachable terminal tuple for d=0,...,9, r=1,...,4 and step weights (1,1),(1,2),(2,5), corresponding to three biases. At each step extend every strict shifted tuple by all binary increment tuples and keep the strictly increasing outputs. Weight each accepted transition by a^(number of ones)b^(number of zeroes). Comparing the integer output weights to the factorial/Vandermonde formula after clearing denominators gave 8,976 exact endpoint equalities over 120 charts.

[Random-matrix endpoint limits for nonintersecting walks](https://projecteuclid.org/journals/annals-of-probability/volume-35/issue-5/Random-matrix-central-limit-theorems-for-nonintersecting-random-walks/10.1214/009117906000001105.full) give broader context; the formulas above are a specific read on marked binary Pascal chains. The fair box reference is [Nemenyi's ordered-chain calculation](https://github.com/eliottcassidy2000/math/commit/5e6ee513865988a04380eb08ec57eb16da01df5b). No assertion is made about Rule 30's center column or about analytic absolute shtukas.
