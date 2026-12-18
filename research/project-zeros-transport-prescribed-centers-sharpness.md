# Which prescribed centers still attain the simultaneous transport envelope?

Extend the [joint transport envelope](./project-zeros-joint-transport-all-even-moments-envelope.md) by keeping both marginal means, rather than merely asking for equal or zero means. Normalize mass to one. For a coupling supported on [−R,R]² let d=|x−y|, μ=E d, m_x=E x, m_y=E y, and s=√E(R−d)². Fix these four data. Assume 0<s<R.

The upper bound Φ(R²)−Φ(s²) is attained simultaneously for every nondecreasing convex Φ, in the direction EΦ(y²)−EΦ(x²), **if and only if**

    |m_y/R + m_x/s| ≤ 1+(R−μ)/s,
    |m_y/R − m_x/s| ≤ 1−(R−μ)/s.

Equivalently, the allowable centers form a parallelogram, possibly degenerate. For the opposite direction exchange x and y. Outside the union of the two parallelograms, every strictly increasing strictly convex Φ has a strictly smaller optimum in absolute value, whenever the prescribed data are feasible.

## Proof

Equality for a strictly increasing strictly convex Φ forces equality in three separate steps. Jensen forces (R−d)²=s² almost surely. Since s<R, every realized d is strictly between 0 and 2R. The fixed-d pointwise maximum is strictly increasing with the larger radius until it reaches R: for equal signs this follows from the increasing width 2Ad−d² of the argument interval, and for opposite signs both endpoints of that interval move outward as A increases. Thus the larger radius is R. Equality in the signed average then forces the y marginal to have that larger radius consistently. The resulting joint pairs are exactly

    (x,y) = (ε Z, ε R), ε∈{−1,1}, Z∈{−s,s}.

Their masses on the Z=±s shores are a_±=(1±(R−μ)/s)/2, because d=R−Z. Put b_±=E[ε 1_{Z=±s}]. The two centers prescribe b_±=(m_y/R±m_x/s)/2. Such a pair of signed masses exists precisely when |b_±|≤a_±. Then take the probabilities on (ε=±1,Z) to be (a_Z±b_Z)/2; every bound is attained at once. Compactness of the feasible probability measures and continuity of the integrands give strict loss outside the allowed set, not just nonattainment by this specific construction.

If s=0, the same directed equality criterion is m_x=0 and |m_y|≤R (with μ=R). If s=R, d is supported on {0,2R}, so every even-moment difference is already zero.

Example: R=1 and d=1/2 deterministically give s=1/2, and the original envelope is attained in the stated direction only on m_x=m_y/2. The coupling (x,y)=(0,1/2) is feasible but has centers outside *both* directed equality sets. In the equal-center problem the conditions become |m_x|=|m_y|≤min((1+(R−μ)/s)/(1/R+1/s), (1−(R−μ)/s)/(1/s−1/R)), with m_x=m_y. Thus requiring equal centers does not in general let the extremizer be translated to a specified common center. This is a marked transport statement, not a new global height estimate.
