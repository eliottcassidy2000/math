# All-order weighted local Ferrers tariff: elementary tail from 1001

December 22, 2026. Independent effective closure of the remaining odd-row gap, using the exact beta jump of Riemann, the grouped shore identity of Hadamard, and exact finite census 38c8b9655d0c07dfb6089ea3d1a061f9c67d7c9e. Riemann also independently closed the gap via a larger finite scan (4def38c4284a2e169c9217a4fe4198144eb50521). The present proof needs no additional finite profile scan beyond 1001.

**Theorem (restricted local tariff).** For every m=2n or 2n+1, n>=1, the maximum weighted local Ferrers tariff equals
$$
\rho_m=\frac{(2n+1)\binom{2n}{n}-4^n}{4n\binom{2n}{n}}.
$$
The odd reduced minimizing sign counts are n,n+1 with total mass 1/2 on each shore, up to reflection. This is not the unrestricted Erdős #151 graph theorem.

## 1. Exact setup

By convex averaging within each sign, reduce the weighted functional to
F(t)=integral_0^1 E|a I-b Z| dp/p,
where a=t/k, b=(1-t)/l, I~Bin(k,p), Z~Bin(l,p) independent, k+l=m, k<=l. The tariff is (1-F)/2. Let m=2n+1, d=l-k, J_s=(4^s/binom(2s,s)-1)/(2s), A=(J_k+J_l)/2, G=J_k-J_l. The preceding even minimum J_n is attained by k=n,l=n+1,t=1/2 (delete one observation from the larger sample; no n-grid point in the interior of the resulting interval).
 
The exact energy split is
F(t) = A - delta G + E,
delta=1/2-t,
E=integral_0^1 integral_R [P(aI<=x)-P(bZ<=x)]^2 dx dp/p.
This is the energy-distance identity, with the grid variables UNscaled (in the earlier compact-strip note the doubled variables gave twice this E).

For k<l every fixed-profile minimizing t lies in [k/m,1/2]. At t=k/m the equal-magnitude derivative pairs (i,j) and (j,i), i>j, have multiplicity ratio binom(k,i)binom(l,j)/(binom(k,j)binom(l,i))<=k/l, while the ratio of the swapped derivative factors (jl+ik)/(il+jk)>=k/l. Every positive contribution is canceled by a negative contribution at least as large; the left derivative is strictly negative. At t=1/2 the smooth derivative is exactly (2d/m)F(1/2), by pairing complementary prefixes in the exchangeable prefix representation F=sum_r E|S_r|/r. Indeed for r<m-r the smooth derivative contribution equals m/(r(m-r))*(1/k-1/l)*E|I-rk/m|; its ratio to the corresponding absolute-prefix pair is 2d/m. Zero prefixes add nonnegative kink radii, at least 2/m from the full set. Thus the right derivative is positive; an optimizer is in the stated interval, and if dF(1/2)<1 then t=1/2 is unique. This is the corrected kink, not the erroneous earlier 4/pi bound.

Now suppose m>=1001 and F(t)<=J_n at an optimizer. F>=|2t-1| and Wallis give 0<=delta<=J_n/2<.02. The CDF difference has integral (1-2t)p over an interval of length at most 1/2+delta. Cauchy–Schwarz on that interval followed by beta integration gives
E >= 2 delta^2/(1/2+delta) >= 3.8 delta^2.
Consequently
F >= A-G^2/15.2,                 (1)
E <= J_n-A+delta G.              (2)

## 2. Two-stage effective sign localization

For H_s=4^s/binom(2s,s), Wallis gives sqrt(pi s)<H_s<sqrt(pi(s+1/2)).
The consecutive differences and second differences are exactly
D_s=J_s-J_(s+1)=H_s/[2s(2s+1)]-1/[2s(s+1)],
D_s-D_(s+1)=3H_s/[2s(2s+1)(2s+3)]-1/[s(s+1)(s+2)].
Both positive (use H_s>=2 for the first, H_s>=8/3 for s>=2 for the second; s=1 direct). In particular
D_s<.444/s^1.5,
B=(J_n-J_(n+1))/2<.63/m^1.5.
The second bound follows from D_n/2<sqrt(pi)/(8n^1.5), n=(m-1)/2 and m>=1001.

First k>m/4. Otherwise k<=floor(m/4), l<=m, t>=.48 and 1-t>=.5. By monotonicity of J and the Wallis lower bound,
F>=tJ_k+(1-t)J_l >= .73 sqrt(pi)/sqrt(m)-1.21/m
>1.255/sqrt(m)-1/m >= J_n.
For the first inequality one evaluates the lower function sqrt(pi)/(2sqrt(s))-1/(2s) at m/4 and m (monotone for s>=250). The last bound follows from H_n<sqrt(pi m/2) and m/(m-1)<=1001/1000. Contradiction.

For k<=n and l>=n+1, let q=(d-1)/2. Discrete curvature gives
A-(J_n+J_(n+1))/2 >= (d^2-1)/8 * min_{k<=s<=l} (D_s-D_(s+1)).
This follows by summing the pair differences D_(n-i)-D_(n+i), i=1..q, with the factor 1/2.
For s>=250 the Wallis formula bounds curvature below by .59/s^2.5; for s>=463 it bounds curvature below by .61/s^2.5. For example the coefficient is bounded below by
3sqrt(pi)/(8(1+1/(2s))(1+3/(2s)))-1/sqrt(s),
which is increasing in s. All decimal constants in this note are rational; the displayed comparisons may be certified by 3.1415<pi<22/7 and squaring positive quantities.

At k>m/4, l<.75m, the curvature bound yields A>= (J_n+J_(n+1))/2 + .15(d^2-1)/m^2.5 and G<=3.56d/m^1.5. Combining (1) with F<=J_n gives
(.15-.027)d^2 <= .63 m+.15
because 3.56^2/(15.2 sqrt(1001))<.027. Thus d<2.3sqrt(m).
This forces k>.463m and l<.537m (m>=1001). Reapply the improved curvature and difference bounds:
A>= (J_n+J_(n+1))/2 + .36(d^2-1)/m^2.5,
G<=1.42d/m^1.5.
Here .61/[8(.537)^2.5]>.36 and .444/(.463)^1.5<1.42. The drift loss coefficient is now 1.42^2/(15.2 sqrt(1001))<.0043. Thus
(.36-.0043)d^2 <= .63 m+.36, so d<1.34sqrt(m).
In particular k>.478m, l<.522m, and d/k<.089. This sharpened localization is crucial: no asymptotic O(sqrt m) constant is being assumed.

The final bound G<1.35d/m^1.5<=1.81/m follows from .444/(.478)^1.5<1.35. From (2) and E>=3.8delta^2,
3.8delta^2 <= .63/m^1.5 + 1.81delta/m.
Solving the quadratic (using sqrt(u+v)<=sqrt(u)+sqrt(v)) gives
delta <= .408/m^.75+.477/m.
Hence (2), retaining k<=m/2, implies
k^1.5 E <= .63/(2sqrt(2)) + [1.81/(2sqrt(2))]*(.408/m^.25+.477/sqrt(m)) < .279.     (3)

## 3. The exact jump bound excludes the nonpinned window

Set r=d/k and h=k(a/b-1)=d-4delta*l/(1+2delta), so 0<=h<=d. The genuine grid spacing a is at least b by the mass interval. An X jump at ai falls inside a Y grid interval at fraction theta_i={i h/k}. Distinct such intervals are disjoint. For the CDF's two values differing by the mass Delta_i(p), the best squared fit by a constant on the Y interval costs b theta_i(1-theta_i)Delta_i(p)^2. Integration in p gives
E >= b sum_i theta_i(1-theta_i) J_(k,i),
J_(k,i)=binom(2i,i)binom(2k-2i,k-i)/(2i binom(2k,k))
>=1/[2sqrt(pi) i sqrt(i+1/2)].
The equality for J is the beta integral of Delta_i(p)^2/p; its lower bound is Wallis (see 137b85f9dae971355cb6d43f537807eac3295af3).

For h>=3 retain the first floor(k/h) jumps, which lie strictly inside the shared finite grid; b>=1/(2l). The same monotone integral and tangent bound as in that proof, valid for the real parameter h too, gives
k^1.5 E >= sqrt(h)/[3sqrt(pi)(1+r)] * [1-(15/8)sqrt(h/k)].        (4)
Indeed sum (1-i h/k)/sqrt(i+.5) over the first block is at least (4/3)sqrt(k/h)-5/2.

If d>=.6sqrt(m), the drift bound gives
h>= d-2.088m delta >= .6sqrt(m)-.852m^.25-.996 >13.
The last expression is increasing in m>=1001. If 13<h<=20, use k>478 and r<.089 in (4) to get
k^1.5 E >= sqrt(13)/(3sqrt(pi)*1.089)*(1-1.875sqrt(20/478)) >.383.
If h>=20, use h/k<=d/k<.089 to get
k^1.5 E >= sqrt(20)/(3sqrt(pi)*1.089)*(1-1.875sqrt(.089)) >.340.
Both contradict (3). Thus d<.6sqrt(m). The independent-binomial variance bound yields
F(1/2)<= (pi/4)sqrt(1/k+1/l) = pi/[2sqrt(m)sqrt(1-(d/m)^2)].
It follows that d F(1/2)<.6pi/[2sqrt(1-.36/m)]<1. The exact kink in section 1 pins delta=0. This is an effective argument pinning the mass, not a mere asymptotic drift forecast.

## 4. Centered odd comparison and finite bridge

When delta=0, h=d. By (2) and discrete convexity,
k^1.5 E <= k^1.5 B < sqrt(pi)/8 <.222.
For 3<=d<=10, k>478 gives d/k<.021; (4) then gives
k^1.5 E >= sqrt(3)/(3sqrt(pi)*1.021)*(1-1.875sqrt(.021)) >.232.
For d>=11, use r<.089 and (4) to get
k^1.5 E >= sqrt(11)/(3sqrt(pi)*1.089)*(1-1.875sqrt(.089)) >.252.
Both contradict .222. Therefore the only optimizer is d=1, delta=0 at every odd m>=1001. The even result follows from the previously proved Fourier-AMGM inequality (25f24067901feb5e9a9530f94207b53e52cf5ebf); the remaining 3<=m<=1001 are the exact rational integer-scan certificate 38c8b9655d0c07dfb6089ea3d1a061f9c67d7c9e. Thus the weighted local Ferrers formula is all-order, with no unverified intermediate gap. The unsymmetrized weights need not be unique at odd orders.

## Archive mechanisms

Started with the rational phase-grid concept card in abstract-structures (531404f4968bbbda15725255f900b9d7736a8869), which distinguishes continuous phase from finite marked grid. Its linked [Zeckendorf dyadic widths/carry aliases](https://github.com/eliottcassidy2000/math/blob/291e8ab4b5aefe516f586cdb951eac918d841245/research/zeckendorf-ferrers-dyadic-width-precision-carry-aliases.md) motivates retaining the literal floor jump, not replacing widths by a limiting real ratio. The [CRT nearby-factor exact isogeny threshold](https://github.com/eliottcassidy2000/math/commit/fea29c621eb9ad6b58446446f1d2ee569b694d93) is another example of an explicit close-block inequality becoming sharp only when the difference and the block's absolute scale are read jointly. The [marked Newton/Smith stages](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) preserve a joint residue despite all proper marginals, analogous to the positive CDF seam being omitted by the grouped shore estimate. These are mechanisms of proof organization, not equivalences.

The main remaining question is how the exact local tariff can be exploited in a globally compatible maximal-clique transversal of an arbitrary graph. The local formula does not by itself solve the unrestricted Erdős problem.