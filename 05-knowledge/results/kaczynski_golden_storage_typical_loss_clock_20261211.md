# Typical hash loss decays faster than its mean

The [exact depth-L mean loss](https://app.slack.com/archives/C0CR5PHT4LR/p1796970520449579) is of exponential order (α/(1+α))^L, α=θ/M. The typical error is smaller: at a fixed number M of equal hash classes, after keeping the L heaviest pieces per class, the lost normalized mass W_L satisfies
  (−log W_L)/L → 1/α almost surely,
  ((−log W_L)−L/α)/(√L/α) ⇒ min(Z_1,…,Z_M)
where the Z_i are independent standard normals. Thus the mean decay is not the right estimate for a typical realized registry; it is slower because 1/α>log(1+1/α). This concerns a fixed gamma-process limit, not uniformity in the inherited arithmetic level or in M.

In a single class, the gamma jumps have intensity α e^(−x) dx/x. The decreasing jumps become the increasing points U_j=E₁(J_j) of a homogeneous Poisson process of rate α. Let S_L=Σ_(j>L) J_j. Since E₁^−1(u)~exp(−γ−u), for all sufficiently large L almost surely
 c exp(−U_(L+1)) ≤ S_L ≤ C exp(−U_(L+1)) V_L,
 V_L=Σ_(j≥L+1) exp(−(U_j−U_(L+1))).
By independent increments V_L has one common law, with E V_L=1+α. Hence log V_L=O_p(1), and also log V_L/L→0 almost surely by Markov and Borel–Cantelli. This sandwiches −log S_L at U_(L+1)+O_p(1) and gives the strong law and CLT by the independent exponential gaps. The corresponding U values across the finitely many classes are independent. The log of the sum of all unnormalized tail masses differs from the largest log tail by at most log M, and dividing by the full gamma mass shifts the log by a fixed finite random variable. These bounded corrections give the stated minimum of normals.

Here the meaningful extra read is a bound on how much mass was lost at the realized depth, not merely clarification of the mean. For example when α=1 and M fixed, the typical number of extra digits of storage per unit of −log loss is 1, whereas the mean scale uses 1/log 2.
