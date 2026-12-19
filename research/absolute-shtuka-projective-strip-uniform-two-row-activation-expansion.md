# Leaving the two-row optimum has a uniform activation barrier

Follow the [fixed-strip interval program](https://github.com/eliottcassidy2000/math/blob/87f3bf05df0d6055c9ec873ecca22d0e95a2ffb6/research/absolute-shtuka-projective-thin-saturated-interval-program.md) and the [first-order row activation test](https://github.com/eliottcassidy2000/math/blob/4da62b17c23d58c6f844694dfacf9bbe5bf3adba/research/absolute-shtuka-projective-strip-no-skipped-rows-and-two-row-stability.md). Allow **arbitrarily many** finite rows, but require total mass eps on rows b>=3. Let F(eps) be the infimum of projective log energy over those profiles. As eps decreases to zero,

    F(eps) = E_2 + (log 3 - (4/3) log 2) eps + eps^2 log eps + O(eps^2),
    E_2 = -3/2 + (2/3) log 2 - (1/2) log 3.

The error constant is absolute, not a function of the largest row. In particular the previously known infinitesimal stability in each fixed strip is stable uniformly when the high rows themselves tend to infinity. This does not optimize strips with a substantial high-row mass.

## Cross interaction and the universal tail bound

By the interval reduction, center all saturated slope intervals. Normalize the masses in rows 1,2 to (w,1-w), and call their energy E(w), height average H(w)=(1-w) log 2, and total unit-mass slope log potential at zero U_w(0). Scaling their width and mass by 1-eps preserves the caps and adds log(1-eps) to the normalized core-core log determinant. Their potential is minimized at zero. Every tail row pays at least log 3 in the height part. Therefore the full energy is at least

    (1-eps)^2 [E(w)+log(1-eps)]
    +2eps(1-eps)[H(w)+log 3+U_w(0)+log(1-eps)]
    +eps^2[log eps + L].

Here L is a universal finite lower bound for a unit-mass strip energy: the normalized tail is obtained by stretching all its slopes by 1/eps, which preserves the row caps after normalization. To get L without any bound on the number of occupied rows, realize its finite interval profiles by primitive columns and use the [universal longer-endpoint count](https://github.com/eliottcassidy2000/math/blob/17e5e41c416b663b20e5d1a0ec643bdf3da116c3/research/absolute-shtuka-projective-automatic-tight-charts-cusp-dichotomy.md). The negative logarithm has mean at most the integral over s>=0 of min(1,12 exp(-s)), namely 1+log 12. Thus L=-1-log 12 works for every finite strip.

At the unique [two-row optimum](https://github.com/eliottcassidy2000/math/blob/5f7eb6d033ba46c33fa2747c30c34fec5ff134ce/research/absolute-shtuka-projective-fixed-strip-two-row-optimum.md) w_0=2/3, we have H(w_0)+log 3+U_(w_0)(0)=-1, directly integrating the two centered uniform intervals. Hence the linear coefficient of the lower bound is -2E_2-3=log 3-(4/3)log 2. Moreover E''(w_0)=2 log 8>0: the second derivative along (w,1-w) is obtained by differentiating the pair endpoint formula. The coefficient of eps is smooth near w_0 and bounded over the full interval, since w log w extends continuously at zero. Away from w_0 the unique minimum of E(w) leaves a fixed gap. In a neighborhood, completing the square in E(w)-E_2 + O(eps |w-w_0|) loses at most O(eps^2). The remainder after extracting eps^2 log eps is uniform in w, by the displayed bound. This proves the lower expansion.

For the matching upper bound, keep w=w_0 and put the entire eps tail on the saturated row-3 interval. Its width is eps/2 and its normalized self-energy is log eps plus a constant. The core potential differs from its center value by O(eps^2) throughout that small interval: it is even and smooth in a fixed neighborhood of its center. The cross-bound error is thus O(eps^3), and the remaining analytic terms are O(eps^2), proving sharpness of the linear and logarithmic coefficients.

For comparison, finite redistribution can improve on E_2: the three-row masses (1/2,1/4,1/4) give

    -3/2 - (37/16)log 2 + (25/32)log 3 + (25/64)log 5 < E_2,

equivalent to the exact integer inequality 3^246 5^75 < 2^572. Thus the activation barrier is not a global claim about the optimum. The remaining question is the large-redistribution strip minimum, not outlier compactness.
