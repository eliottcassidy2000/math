# Four tetrahedra: the exact zero-rail elliptic trace

December 10, 2026. Starting from [Euler's paired-variable bias calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796901383857029) and [record-constant question](https://app.slack.com/archives/C0CR5PHT4LR/p1796901404710639), the lower-order zero-rail term is the trace of one fixed elliptic curve. This uses the older [Paley elliptic trace move](https://github.com/eliottcassidy2000/math/commit/b0db26ae283361d2fea712d6a4926108a3c51160): turn a product of marked quadratic characters into a signed Frobenius trace. Here the map is the ratio of the pair sums, not a tournament orientation.

For an odd prime p≥5 let χ be the quadratic character extended by zero, and put a_p=p+1−#E(F_p) for E:y²=x³+x²+x. Write σ_p(N) for the four-variable local density of Σ(4x_i³−x_i)=3N. Then exactly
     
    σ_p(0)=1+2/p−(1+a_p+3χ(−3))/p².

Furthermore this equals the maximum local density at every p≥5. The autocorrelation argument below removes the finite-prime qualification. The archimedean and minor-arc arguments are separate; this does not extend [Gauss's density-one four-term result](https://github.com/eliottcassidy2000/math/commit/098855f026a13128acd9c15abf6ea865fc8dfd71) to every target.

## Finite field calculation on the zero rail

Under v_i=2x_i the equation is Σ(v_i³−v_i)=6N. Reverse the signs of the last pair and use pair sums s,t and differences d,e. After multiplication by 4 the equation becomes h(s)−h(t)+3s d²−3t e²=24N, where h(s)=s³−4s. For s,t nonzero, the quadratic count is p−χ(st)+pχ(st) times the indicator of h(s)=h(t), where the last expression means p−χ(st)+pχ(st)·1[h(s)=h(t)]. The sum of −χ(st) is zero. The equality curve is the union of s=t and s²+st+t²=4.

The diagonal contributes p−1 to Σχ(st) and its intersection with the conic contributes 1+χ(3). On the conic set t=rs. For r≠0, the number of s is 1+χ(1+r+r²) except that it is zero at the roots of 1+r+r², since the right hand side is 4. Each such root is a square (it has order 3 in F_p^×), so the conic contribution is −a_p−1−χ(−3). For one zero pair sum, each of the two cases contributes p[(p−1)−χ(3)−χ(−3)], using Σ_t χ(4−t²)=−χ(−1). The two-zero case contributes p². Thus for every N≡0 mod p the total mod-p count is

    A=p³+2p²−p[4+a_p+3χ(3)+3χ(−3)].

Pair-count convolution directly checked this identity at p=5,7,11,13,17,19,23,29,31,37,47,53,73.

## All higher digits and the maximum on the rail

Set r=6 if χ(3)=1, and r=0 otherwise. Exactly r mod-p solutions on the zero rail are fully critical: there are two positive and two negative critical roots in each. The other A−r solutions lift regularly. In each critical box, the critical center is exactly zero and the measure-preserving Morse substitution from the [depth-two note](https://github.com/eliottcassidy2000/math/commit/c7d59f7ec845e6d45b3f48f3bfe1fd2cbe08cb45) gives p² times a nondegenerate split rank-four form Q. Its determinant is a square, so its mod-p counts at nonzero and zero targets are p³−p and p³+(p−1)p respectively by the four quadratic Gauss factors. Let ρ_Q be the normalized quadratic density. Then for all N divisible by p,

    σ_p(N)=(A−r)/p³ + r·1[p²|N] ρ_Q(3N/p²)/p².

For units u, ρ_Q(u)=1−p^−2. For p|u the nonzero residue vectors contribute b=1+1/p−1/p²−1/p³; add p^−2 ρ_Q(u/p²) when p²|u. Hence ρ_Q has maximum ρ_Q(0)=b/(1−p^−2)=1+1/p, by iterating this bounded recurrence. Substitution yields σ_p(0)=A/p³+r/p², exactly the stated formula. Among N with p|N, the maximum is at N=0 in Z_p (and on the entire rail if r=0). A Fourier argument now rules out every off-rail maximum, without an asymptotic estimate. Direct convolutions modulo p³ also checked N=p,p²,2p² at p=5,11,13.

## The maximum is exact at every odd p≥5

At any finite modulus q=p^k, put B_q(u)=#{(x,y) mod q : g(x)+g(y)=u}, with g(x)=x³−x. Oddness makes B_q even, so the four-slot count at a target T is the autocorrelation Σ_u B_q(u)B_q(u−T). It is largest at T=0 by Cauchy–Schwarz. Passing to normalized limits gives M_p=σ_p(0) at every p≥5, not just large primes.

There is strict inequality off p|N. The difference of the normalized counts at 0 and T has nonnegative contributions at each primitive conductor, since the complete sums of odd g are real and their fourth powers are nonnegative, paired with 1−cos(2πaT/q). At conductor p some nonzero frequency has nonzero complete sum: g is not a permutation. Indeed the conic x²+xy+y²=1 has p−χ(−3) points by the binary quadratic count and at most two diagonal points, giving distinct x,y with g(x)=g(y). If p does not divide T, the conductor-p gap is strictly positive and survives all later depths. On the zero rail when χ(3)=1, the split rank-four recurrence above has a strict maximum only at N=0 in Z_p: every finite valuation terminates at either a strictly smaller seed or the disallowed depth-one case. When χ(3)=−1, every multiple of p gives the same maximum because there are no critical boxes. Thus the fixed elliptic formula evaluates the maximum for every p≥5, with only the fixed factors at 2 and 3 left in Euler's constant.

## Companion consequence for fully critical five-slot tubes

[Heraclitus's per-tube bound](https://github.com/eliottcassidy2000/math/blob/68dfa56d8cb803aa921d1ad8e57a31fc101901dd/05-knowledge/results/pollock_five_critical_tubes_larger_phase_exponent_20261210.md) is also simultaneous over all eligible fully critical tubes of a fixed modulus at the same strict threshold η<1/12. There are at most 32^ω(R)=O_ε(R^ε) root choices. Union bound the per-tube exceptional count O_ε(X^(5/6+ε)) over these choices, and divide by at least X/R²+O(1) eligible targets if there is any tube at all. The loss is absorbed in ε; this does not admit near-critical or smooth tubes at that exponent. For each p|R the six signed center values are distinct modulo p², since the possible sign sums differ by at most 10 and the individual critical value is a unit. A target eligible at a fixed prime can therefore fix a sign count without fixing the five individual signs.
