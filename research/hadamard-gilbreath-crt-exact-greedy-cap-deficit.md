# The first unchosen greedy pair measures the error of the fractional CRT cap

In the [effective finite optimizer roster](https://github.com/eliottcassidy2000/math/blob/3a3fd3ca2930e521b27a89cb76f868283bd2c0a5/research/gilbreath-crt-effective-finite-optimizer-roster.md), each retained branch is a strict greedy continuation after a finite prefix. Let X be a branch's exact mass. At a greedy-stage prefix n, let S_n be its mass, U_n the CRT score, V_n the one-slot slope magnitude, W_n the pair coefficient, t_n=U_n/V_n, and B_n=S_n+t_n. Write x_n for the next weight. In the eventual greedy regime,

    B_n − X = (−W_n/V_n) x_n t_(n+1)
              + O(t_(n+1) t_(n+2)),
    B_n − X ∼ (−W_∞/V_∞) x_n x_(n+1).

In particular the cap error is a product of two successive *different* scales, not the single-scale bound t_n or t_n². This gives faster certified interval comparisons without claiming an equality test for distinct branches.

The [exact affine update](https://github.com/eliottcassidy2000/math/blob/a7e7ab69eca879f3b3b80274ceaacd4630c8a0d6/research/gilbreath-crt-asymptotic-forced-prime-recursion.md) reads U_(n+1)=U_n−V_n x_n and V_(n+1)=V_n−W_n x_n. Hence

    B_n − B_(n+1) = (−W_n/V_n) x_n t_(n+1).

Every term is positive and rational. The caps decrease to X, so their errors are exactly the sum of this telescope. The coefficient −W_n/V_n is positive, bounded above, and bounded away from zero in the cited regime; for example |W_n|≤36 and V_n≥0.4. Since ordinary cube intervals give t_(n+1) ≤ C t_n^(4/3), beyond a fixed effective scale t_(n+1) ≤ t_n/2. Now x_n≤t_n and summing the geometric ratio bounds the telescope after the displayed first term by 120 t_(n+1)t_(n+2). This also gives a certified interval

    B_n − 120 t_n t_(n+1) ≤ X ≤ B_n.

The constants may be enlarged to cover any chosen verified entrance checkpoint. All estimators use the *same* marked branch's state; using another branch's cap update would not be valid.

The products defining U,V,W converge since the weights are summable. Also x_n=t_n−(V_(n+1)/V_n)t_(n+1), so x_n/t_n→1. The geometric error remains little-o of the first term because t_(n+2)/t_n→0. This yields the asymptotic. With the cube estimate the cap error is O(t_n^(7/3)), and one exact subtraction improves it to O(t_(n+1)^(7/3)). For a sufficiently small fixed entrance t_0, the logarithm of reciprocal precision grows at least geometrically with greedy depth, hence only O(log log(1/ε)) further greedy choices are needed for an interval of width ε; this counts prime-selection stages, not bit complexity or the cost of entering the finite roster.

This is an exact evaluation result for the formal CRT optimum. It does not decide whether two roster values tie or assert anything about consecutive-prime runs.
