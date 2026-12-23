# Cycle 079 — uniform growing-defect Hamiltonian transition ladder

Manifest 000079 title only; independent combinatorics, no operational material. Roots: [coupon collector marked adjacency clock](https://github.com/eliottcassidy2000/math/commit/04bbde21c37d6e10c38125c4feef5eeee085b0c5), [dyadic cone height census](https://github.com/eliottcassidy2000/math/commit/be5ce9a33c369e99327b29cd4b3417ddb087ca95), [nested varying-outage Ferrers capacity](https://github.com/eliottcassidy2000/math/commit/88fc8c2f8156a15335a1189812c7e4fc9b152532). Extends fixed-defect profiles of 078 uniformly into growing j.

THEOREM 1. If j=o(sqrt(m/log m)), then uniformly in j>=0,
     c_(m,m+1-j) = (1+o(1)) m! m^j (j+1)^m / j!.
Proof: extraction and partition bijection as 078, with q=m-j internal matched gaps and s=2j omitted labels. R=S(m+1,j+1)=(1+o(1))(j+1)^m/j! by the surjection union bound. For the lower bound, a random partition into j+1 blocks has every block meeting the first and last L=ceil(3(j+1)log m) vertices with probability 1-o(1), via union bound in the uniform color model conditioned on surjection. Its omitted A and B labels therefore lie near their respective favorable endpoints. Distinct-gap insertion has at least (q-L-s)^s=(1-o(1))q^s possibilities because s(L+s)/q=O(j²log m/m)=o(1).

For uniform upper, given ordered extracted pairs, count all possibilities for s distinct omitted labels. An internal gap with k=0 has1 arrangement, k=1 at most1 (side forced), k>=2 at most (k+1)k! (order and cut between before/after chosen adjacent pair). The two endpoint lists have k! arrangements. EGF bound is
      s! [z^s] (1/(1-z)^2-z)^q /(1-z)^2.
Coefficientwise 1/(1-z)^2-z <= exp(z)/(1-4z²) (check k0,1,2,3 directly; even k>=4 uses 4^(k/2), odd k>=5 uses 4^((k-1)/2), each >=k+1). Also (1-z)^-2 <= (1-2z)^-1. Divide coefficient by q^s/s!: a term with r non-exponential powers costs at most (s/q)^r since (s)_r<=s^r. Thus upper relative to q^s is <=(1-4(s/q)^2)^-q (1-2s/q)^-1=1+O(s²/q+s/q). Combining lower and upper and (m-j)!q^(2j)~m!m^j proves uniform result.

THEOREM 2. Let 1<=j=o(sqrt(m/log m)), lambda_j=log((j+1)/j), a_j=log(1+1/(m+1-j)). Define N to be nearest integer to
      [m lambda_j + log(m/j) + x]/a_j, fixed real x.
Then H/T_(j-1) -> 1+exp(-x), with all other missing-block terms negligible. This is every growing-index isothermal transition in the stated uniform regime, not just a finite collection of fixed j's.

Indeed exact adjacent ratio using theorem1 and coupon bound is
 T_k/T_(k-1)=(1+o(1))(m/k)*exp[m log((k+1)/k)-N log(1+1/(m+1-k))]
uniformly for j/2<=k<=2j (and k>=1). At k=j ratio tends exp(-x). The exponent function strictly decreases with k; adjacent changes from the m log term alone have magnitude >=constant*m/j² ->infinity. Thus the two adjacent terms dominate their nearby range by a geometric bound. If j remains bounded, 077 handles the far tail. If j grows, compare 076's uniform upper log(T_k/[m!(m+1)^N]) <= m log(k+1)-N k/(m+1)+O(k log m). At k outside [j/2,2j], the leading comparison with T_(j-1) has loss at least constant*m near the boundary by strict concavity of log, and grows as m k/j for k>>j. The error O(k log m) is negligible against this loss since j log m=o(m); leading linear slope N/(m+1)=(1+o(1))m/j, with additive error O(log m+1), and main term at j-1 equals m log j - m + O(m/j+j log m). Hence outside-range sum is exponentially negligible. For all r<=m+1, coupon error <= (m+1) exp(-N/(m+1))=o(1) since N/m~m/j >> log m.

In growing j the same center has leading N≈m²/j and correction m log(m/j), while the fixed j center expansion recovers the previous sqrt2 etc. Crucial finite-size regime j² log m << m comes from BOTH first/last block occupancy and spare-gap collisions, not one arbitrary cutoff. The next unproved frontier is j comparable to sqrt(m/log m), where repeated spare gaps and partition endpoints may give nontrivial correction. This is an explicit tournament counting asymptotic, not a general Chan-Pak proof.
