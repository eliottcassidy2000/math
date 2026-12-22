# Near-maximal certificate length: a residual colored-partition cutoff

Gauss's interior tilted fixed-length asymptotic leaves the edge d/sqrt(n) approaching sqrt(2/c), where the residual mass is small compared to d^2. Use Hadamard's exact bank series (8eb098afc4e9b376503362e8522b8503ec0d3707) with c=b+1>=4 fixed.

Write s=n-c T_d>=0 and let P_c(s) count unrestricted c-colored partitions of s. The exact length-d bank count is

    A_c(s,d)=[q^s](1+q^(d+1)) product_(j=1)^d (1-q^j)^(-c).

In particular A_c(s,d)=P_c(s) for s<=d, and A_c(d+1,d)=P_c(d+1)-(c-1). The first boundary loss is precisely c forbidden colors minus the one optional mark. For s potentially much larger than d, the relevant cutoff is instead a Gumbel scale.

## Exact fixed-residual-mass Gumbel crossover

Let s tend to infinity, epsilon=pi sqrt(c/(6s)), and choose integer d so epsilon d-log(c/epsilon) tends to x real. Then

    A_c(s,d)/P_c(s) -> exp(-exp(-x)).

The optional mark contribution divided by P_c(s) tends to zero. Hence the bounded separator sizes in the robust-bank model have a sharp transition at d ~ epsilon^-1 log(1/epsilon); no appeal to the interior strict-partition saddle is necessary.

## Proof

Under an unrestricted colored ordinary-partition Boltzmann law at q=exp(-epsilon), the multiplicities M_(color,k) are independent geometric variables with P(M>=a)=q^(ka). Let S=sum k M be residual mass. Its mean is c pi^2/(6epsilon^2)+O(1/epsilon), by Riemann sum for x/(exp(x)-1); variance asymptotic c pi^2/(3epsilon^3), by the same method on x^2 exp(x)/(exp(x)-1)^2. These integrals are convergent and evaluate by expansion in positive exponentials. The event E of no parts larger than d is independent of all multiplicities <=d, and

    log P(E)=c sum_(k>d) log(1-q^k) -> -exp(-x),

because c q^(d+1)/(1-q)->exp(-x), while the sum of q^(2k) is O(epsilon) in this regime.

We need the ratio of probabilities of exact mass s with and without the cutoff, not only its Boltzmann probability. Let S_d=sum_(k<=d) k M. The deleted mean is O(epsilon^-1 log(1/epsilon)), from the geometric sum of k q^k; deleted variance O(epsilon^-2 log^2(1/epsilon)). These are o(epsilon^-3/2) and o(epsilon^-3), respectively. Thus S and S_d have the same limiting centered local Gaussian probability at s. For a direct lattice proof: for k from ceil(1/(2epsilon)) through floor(1/epsilon), each geometric characteristic factor has modulus <=exp(-C sin^2(k theta/2)) for an absolute C>0. Both arrays contain these indices. The geometric-sum argument gives exponential suppression off |theta|<=epsilon^(3/2) log(1/epsilon), since the phases run over a consecutive interval of length of order 1/epsilon. More explicitly when |theta| <=epsilon the bound follows from pairwise phase differences and 1-cos u>=C u^2; for larger theta use the normalized geometric sum with its uniform gap from one. In the major interval, expand the centered characteristic logs. The sum of third absolute cumulant bounds is O(epsilon^-4): for each k the bound is O(k^3 q^k/(1-q^k)^3), whose sum is a convergent Riemann sum at scale epsilon^-4. Multiplying by theta^3 gives o(1) on the major interval. The variance rescaling and Gaussian domination now give the same local probability asymptotic for both S and S_d, at s or at s-d-1; the latter shift is o(epsilon^-3/2).

Therefore the unmarked bounded coefficient divided by P_c(s) equals P(E)*P(S_d=s)/P(S=s) -> exp(-exp(-x)). The marked coefficient has the analogous ratio q^(d+1)*P(E)*P(S_d=s-d-1)/P(S=s); q^(d+1)=O(epsilon), so it vanishes. This proves the fixed-residual-mass claim.

The elementary first-loss identity follows by expanding the first missing Euler factor: at degree d+1 the unrestricted product has c new singleton possibilities, whereas the optional mark adds exactly 1.

## Three archive transfers

* [Named Pascal-pair Gumbel crossover](https://github.com/eliottcassidy2000/math/commit/45c8196b08c8107730349be6847b8f74de8a6783) retains the marked extreme coordinate. Here the extreme is the largest separator part among c colors.
* [Two-phase Cantor Pell quotas](https://github.com/eliottcassidy2000/math/commit/394c41f4f62ebe58f974608705ecb705c75d279b) prices a sharp covering cutoff rather than mean behavior. The present geometric tail is homogeneous, so no two-phase correction appears.
* [Coordinatewise restricted Habiro partition cuts](https://github.com/eliottcassidy2000/math/commit/981c3effce99b4568cc8d146bbcec89a910f2dfa) retains distinct palettes. The c color restriction here is literally c independent separator families subject to a common maximum size.

This is the high-density boundary of marked robust-bank enumeration, not a fixed-n result on unmarked tournaments.
