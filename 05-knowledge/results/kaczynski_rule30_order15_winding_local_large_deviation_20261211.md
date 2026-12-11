# The order-15 block family has a full local winding law

2026-12-11. [Shannon's zero-integral-winding law](shannon_rule30_order15_integral_winding_entropy_20261211.md) sits in an exact saddlepoint family. The typical winding is not zero; it is about .044508n on the phase-closed width-n family. Here are the local law and the fixed-winding support.

Use return blocks (L,W)=(7,1),(12,0),(30,-1), and accept W_total=w only when 15 divides w. For u>0 let r=r(u)>0 solve

    u r^7 + r^12 + u^(-1) r^30 = 1.

These three terms are probabilities for a tilted block distribution. On this distribution define

    a(u)=E[W]/E[L],       v(u)=E[(W-a(u)L)^2]/E[L].

Then a is a strictly increasing bijection from positive u to (-1/30,1/7): differentiating the normalization gives -d log r/d log u=a, and da/d log u=v>0. The endpoint limits follow by domination of the shortest positive or negative pure block under large positive or negative tilt.

For integers w divisible by 15 with w/n in a fixed compact subset of that interval, let u solve a(u)=w/n. The number of labeled phase-closed boards of width n and exact winding w is uniformly

    15 r(u)^(-n) u^(-w) / sqrt(2 pi n v(u)) · (1+o(1)).    (1)

This includes the Gaussian window around the typical positive drift at u=1. There r≈.9193584981, a≈.0445076494 and v≈.0754360926. Dividing (1) by the total phase-closed count gives a lattice-normal law at the central scale with spacing 15. At w=0 the saddle is u=r^(23/2), r=Shannon's sigma, and (1) gives his zero-winding constant.

For fixed accepted w, the support is exactly the offset plus the semigroup <12,37>, where the offset is 7w for nonnegative w, or 30|w| for negative w. Thus its last missing width is offset+395. There is also an exact reflection: for w>0, exchanging the positive and negative blocks sends width n to n+23w, and the labeled counts divided by their respective widths agree. The width normalization is needed because the spatial starting point is marked.

## Derivation of the local asymptotic

The pointed generating series (before discarding windings not divisible by 15) is

    15 z d/dz [-log(1-u z^7-z^12-u^(-1) z^30)].

For positive u its leading z-pole is r(u), with coefficient 15 r(u)^(-n). The same simple pole and an exponentially smaller error persist for u exp(it) near the positive axis. Away from t=0 there is strictly larger z-radius: equality on the candidate torus would force simultaneously z^12 positive, u z^7 positive and u^(-1) z^30 positive after taking phases. The first and the product of the other two give phases z^12=z^37=1, so z and u have zero phase by gcd(12,37)=1. Compactness makes the gap uniform for u in a compact positive interval.

In Cauchy's integral for extracting w, the expansion of -log r(u exp(it)) has linear term i a(u)t and quadratic term -v(u)t²/2, from the two derivative identities. The saddle choice cancels the linear term from exp(-iwt); the Gaussian integral produces (1), while the off-saddle portions are exponentially small or Gaussian-scale negligible. The same aperiodicity shows the class of windings 0 mod 15 has asymptotic mass 1/15 in the unfiltered count, so the total labeled phase-closed count is asymptotic to r(1)^(-n). The fixed support and exact reflection follow by setting the positive and negative block counts to differ by w in the multinomial formula. Nothing here concerns a single-seed temporal period.
