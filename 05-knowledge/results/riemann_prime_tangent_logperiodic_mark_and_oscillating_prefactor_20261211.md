# A fixed periodic sharpening can leave a mark or make the prime-tail prefactor oscillate

The [logarithmic sharpening law](https://github.com/eliottcassidy2000/math/commit/916c47802d53b26f76d93f74b2ea42d5af146589) leaves a random scale in the tangent coordinate, and [Parmenides's iterated law](https://app.slack.com/archives/C0CR5PHT4LR/p1797020836497489) gives a uniform address at any fixed iterated-log depth. A fixed periodic ripple distinguishes two clocks: periodicity in the address preserves an extra random phase; periodicity in the log of the address makes the leading prefactor itself fail to converge.

Use the [actual-prime merged saddle](riemann_mixed_prime_tail_bivariate_prefactor_and_overshoots_20261211.md), its hard normal U and normal-scale tangent W, with center a sqrt(z), c as in the logarithmic law, and sharpening parameter 1<<b=O(sqrt(z)). Let L_0(s)=s and L_j(s)=log(1+L_(j-1)(s)); fix a depth r>=1 and put T=L_r(b). At S=b|W-c| use the hard boundary

    U >= a sqrt(z) + g(S),
    g(s)= L_1(s)+...+L_r(s)+H(L_r(s)),

with H fixed bounded and Lipschitz. Write D(a,c) for the joint limiting normal density at (a,c). Then the event probability is

    (1+o(1)) exp(K-t·m-a sqrt(z)) · [2 D(a,c)/(b sqrt(z))]
                           · integral_0^T exp(-H(u)) du.

More strongly the conditional law of the address u=L_r(S) is asymptotic for the following tests to the measure proportional to exp(-H(u)) du on [0,T]: continuous tests of u/T, and products with continuous periodic tests of u. The side is fair, and the hard excess above the boundary is Exp(1); both are asymptotically independent of those address tests.

## Two ways of reading a periodic mark

* If H is P-periodic, the leading integral is T times the period average of exp(-H). The macroscale u/T tends to Uniform[0,1]. The phase u mod P does **not** become uniform: it has normalized density exp(-H) on its period, independently of the macroscale, side, and excess. Thus replacing the ripple by its average is correct for the probability but wrong for the full marked law.
* Let H(u)=h(omega log(1+u)), with omega nonzero and h continuous Lipschitz and 2pi-periodic. If phi=omega log T mod 2pi converges along a subsequence, the leading integral divided by T tends to

      M(phi)=integral_0^1 exp[-h(phi+omega log v)] dv.

  The conditional macroscale density is exp[-h(phi+omega log v)]/M(phi) on 0<v<1. If h is nonconstant, M is nonconstant: if c_n are the Fourier coefficients of exp(-h), the coefficients of M are c_n/(1+i n omega), none of the nonzero modes being killed. Thus even the prefactor can oscillate at a fixed depth with a fixed boundary profile. This does not require inserting a z-dependent phase into the event.

## The shell step

The exact identity dL_r(s)=exp[-sum_(j<=r)L_j(s)]ds converts a continuous tangent mass directly into exp[-H(u)]du. To show that the arithmetic measure retains it, cut into shells S in [2^j,2^(j+1)] and work first on the interior address range delta<=L_r(S)/T<=1-delta. At each shell use the tilted coordinates (U-a sqrt(z)-g(2^j), S/2^j), with sign kept separately. The rescaling width b/2^j tends to infinity uniformly on this interior and is O(sqrt(z)); the normal center tends to a because g(2^j)=O(log b)=o(sqrt(z)). The compact-frequency local limit and translated box bounds from the logarithmic proof apply.

In x=S/2^j between 1 and 2, the variation of each L_i(2^j x) is uniformly bounded and Lipschitz in x. Thus the family of shell boundary increments g(2^j x)-g(2^j), and the indicated address test factors, is uniformly bounded and equicontinuous. Local convergence is uniform over this family: otherwise a failing sequence of shells has a uniformly convergent subsequence, to which the same local limit and the zero-area boundary argument apply. Integrating exp of minus the hard excess gives the shell's mass D(a,c)/(b sqrt(z)) times its exact s-integral of exp(-g(s)), with a relative o(1) error uniform over interior shells for the mass. The result for bounded address tests uses the same formula with additive uniform o(1) times that shell scale. A fixed excess interval factors as its Exp(1) mass.

Up to S=b the excluded initial and final address portions are O(delta T+1)/(b sqrt(z)) by the translated unit-box bound and boundedness of H. Beyond S=b the pooled unit bound, without requiring the tangent, gives only O(exp[-sum_j L_j(b)]/sqrt(z))=O(1/(b sqrt(z))). Let delta tend to zero. This proves the arithmetic formula and tests, without assuming a Fourier window that grows with b. Periodic integration proves the first case; after u=Tv, dominated convergence proves the second. The Mellin multiplier on a Fourier mode follows by integrating v^(i n omega).

Replay: midpoint integration with h(theta)=0.7(1-cos theta), omega=0.8, gives a periodic-address average 0.559306 and subsequential prefactors from about 0.300 to 0.875 over 16 logarithmic phases. These are limiting coefficient checks, not finite-prime tail counts.
