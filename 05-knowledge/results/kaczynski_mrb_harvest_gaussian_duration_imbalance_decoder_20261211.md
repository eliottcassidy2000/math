# A Gaussian decoder for the two MRB occupation durations and local time

2026-12-11. This is for the inverse-occupation corrected Haar tangent, not finite MRB peaks. Start from [Gauss's local-time split](gauss_mrb_signed_height_profiles_local_time_split_20261211.md): Z=L^0_J/2 is Exp(1), and given Z=z, the two occupation durations T_+,T_- are independent Brownian first-passage times to z with drift 1/2 and variance rate 1. Set J=T_++T_-, U=T_+/J.

Here is an exact simultaneous decoder. Independently draw J~Gamma(1/2,scale 8) and three standard normals G_1,G_2,G_3. Put R=sqrt(G_1²+G_2²). Then

    (T_+ - T_-)/J = G_3 / sqrt(R²+G_3²),
    L^0_J / sqrt(J) = R.

Thus U is uniform, independent of J. Given both durations, Z is sqrt(J U(1-U)) times a chi-3 variable. Given J and L^0_J, the standardized odds of the duration imbalance is a fresh normal:

    (L^0_J / sqrt(J)) * (T_+-T_-) / (2 sqrt(T_+ T_-)) ~ N(0,1),

independently of J and L^0_J. Near zero local time the share moves toward the endpoints; at large local time it concentrates near one half. This is distinct from the extrema-share law.

## Exact calculation

The drifted first-passage density at t is z/(sqrt(2π)t^(3/2)) exp(-(z-t/2)²/(2t)). Multiplying both densities by exp(-z) cancels the two linear terms in z. Thus the joint density on t,s,z>0 is

    z²/[2π(ts)^(3/2)] exp[-z²(t+s)/(2ts) - (t+s)/8].

Integrating z gives exp[-(t+s)/8]/[2 sqrt(2π)(t+s)^(3/2)]. Changing to J=t+s, U=t/J, whose Jacobian is J, gives the independent Gamma and uniform marginals. Before integrating, the same density gives Z=sqrt(J U(1-U)) C with C~chi_3 independent of (J,U). A uniform cos(latitude) W=2U−1 and independent radius C form the third coordinate and radial part of a three-dimensional standard Gaussian. The perpendicular radius is C sqrt(1-W²)=2Z/sqrt(J), giving both equations. The normal odds formula is the third coordinate itself.

The shared local time gives positive unconditional covariance 4 as in Gauss's note, while fixing the total gives the opposite covariance -J²/12. Indeed E T_+|J=E T_-|J=J/2 and Var(U)=1/12. Since E J²=48 and Var J=32, the unconditional covariance is -48/12+32/4=4. The two kinds of conditioning reveal different mechanisms, not a discrepancy.
