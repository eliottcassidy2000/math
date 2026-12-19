# The optimal primitive strip has no row holes, but its mass objective is not convex

Use the [saturated interval program](https://github.com/eliottcassidy2000/math/blob/87f3bf05df0d6055c9ec873ecca22d0e95a2ffb6/research/absolute-shtuka-projective-thin-saturated-interval-program.md) for the first H positive rows. Row j can use a slope density up to c_j=φ(j), and has radial price 2 log j per unit of mass. Its minimizing centered interval at fixed mass m_j has length l_j=m_j/c_j. Write f for the sum of row densities and U_f(t)=∫f(s) log|t−s| ds.

## Exact support and activation test

At any global minimum, fill the rows by increasing j at each slope, up to each cap. Otherwise move positive mass at the same slopes from a higher row to a cheaper unsaturated row. This preserves f and the log interaction while strictly lowering the radial price. Rearranging each resulting row back to centered saturated intervals cannot increase the objective. Therefore the active rows form an initial segment 1,…,J. Their positive interval lengths descend. In fact they descend *strictly*: differentiating with respect to a positive mass gives

    ∂E/∂m_j = 2(log j + U_f(l_j/2)).

Changing interval mass at a boundary moves half to each endpoint, and U_f is even. For an individual centered interval of length l, the potential derivative for t>0 is log((t+l/2)/|t−l/2|) times its positive density. Thus U_f is strictly increasing on t>0, and two active rows with different log j cannot have equal positive length at a constrained minimum. All positive rows obey log j+U_f(l_j/2)=κ. An inactive next row gives the one-sided condition log(J+1)+U_f(0)≥κ, if J<H. If the inequality is reversed it strictly improves to activate that row. These are necessary conditions, not a convex optimization certificate.

Equivalently, an optimal angular density in slope coordinates is a decreasing step function of |t| taking the cumulative totient values C_j=Σ_(i≤j)φ(i). At level C_j the local radial price is 2Σ_(i≤j)φ(i)log i. This removes arbitrary row subsets from any search over first-H strip optima.

## Why the first-variation condition is not a sufficiency proof

The mass objective is not convex even for the first three rows, and even inside the strictly ordered-length region. Start with lengths proportional to 1, 1/2, ε, normalize the total mass to one, and exchange an infinitesimal amount between rows 1 and 3 while holding row 2 fixed. For consistency take 0<ε<1/2. The row-3 self-energy m_3²(log(m_3/c_3)−3/2) contributes second derivative 2 log l_3, which tends to −∞ as ε→0. Every cross derivative involving the third row and an interval of positive limiting length remains bounded: the interval formula uses F''(x)=log|x| at the two nonzero distances (l_i±l_3)/2. The row-1 self term and terms involving only rows 1 and 2 have bounded derivatives since their limiting lengths are positive and distinct. The total directional second derivative is therefore negative for sufficiently small ε. This rules out using first-order stationarity or a generic convex solver as a proof for all finite strip widths.

Numerical optimization is still useful for upper profiles; for example a projected descent gives about −1.64599 by row 20, close to but above the disk coefficient −1.64703. That is not a lower bound, an optimality certificate, or a calculation of the unrestricted coefficient.
