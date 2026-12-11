# Sharp derivative-scale cutoff for the independent prime tail (Erdős #50)

Euler's support threshold near 3/4 truncates at h^(-2) using the first tail moment. The following sharp tail law reduces that cutoff to just above h^(-1), including a second-order transition. It is a statement about the independent tail, not about the weighted mass of atoms in the retained window.

Let B_p be independent Bernoulli variables with success probability 1/p, and T_Y=sum_{p>Y} -log(1-1/p) B_p. Write L=log(1/h), l=log L, and for a fixed c>0 take Y=c L/(h l). Then

    log P(T_Y >= h) = -2c L + c(1-log(2c)) L/l + o(L/l).          (1)

More precisely, on the derivative-scale boundary
     
    Y = L/(2h l) (1+A/l),        A fixed,

one has

    log(P(T_Y >= h)/h) = (1/2-A) L/l + o(L/l).                  (2)

Thus at the uncorrected leading cutoff the tail probability is *larger* than derivative scale by exp((1/2+o(1)) L/l). A second-order correction A>1/2 makes it o(h), whereas A<1/2 does not. Strictly greater instead of greater-or-equal has the same assertions, by the tilt lower bound below.

## Endpoint cumulants

Put z_p=Y[-log(1-1/p)] and X=Y T_Y, and denote its log moment generating function by K_Y(t). For t=2 log log Y+O(1), its first three derivative rows (orders 0,1,2) satisfy, uniformly on fixed bounded offsets,

    K_Y(t), K_Y'(t), K_Y''(t) = (1+o(1)) e^t/(t log Y).           (3)

For order zero, the exact summand is log(1+(e^(t z_p)-1)/p). Replacing by the linear term has total error O(e^(2t) sum_{p>Y} p^(-2))=O(e^(2t)/Y), negligible here. The first two derivatives differ from their corresponding linearized rows by the same bound, since z_p<=1+O(1/Y). All derivatives exist by summable comparison on compact t-intervals. On Y<p<=2Y one can replace z_p by Y/p at negligible error and drop the -1 in order zero, whose total contribution on that interval is O(1/log Y). On p>2Y use z_p=O(Y/p) and e^(t z_p)<=e^(t/2+O(t/Y)). In order zero the subtraction of 1 then gives the bound O(t e^(t/2)/log Y), using sum_{p>2Y} 1/p^2=O(1/(Y log Y)); the first and second derivative tails obey the same bound. These are little-o of the right side of (3).

On (Y,2Y], partial summation with the classical quantitative [prime number theorem](https://dlmf.nist.gov/27.12) replaces the prime sum by
     
    integral_Y^(2Y) (Y/x)^j e^(tY/x) dx/(x log x),  j=0,1,2.

For example the PNT error O(Y exp(-b sqrt(log Y))) times the endpoint and total variation of the weight O(e^t/Y) is negligible. With z=Y/x the integrals equal (1+o(1))/(log Y) times the integrals of z^(j-1)e^(tz) on [1/2,1], hence are asymptotic to e^t/(t log Y) for each j. The extra 1/t is important: the effective prime strip has relative width 1/t, rather than a full dyadic interval.

## Matching upper and lower bounds

Set r=hY. More generally suppose r=(c+o(1))L/l for fixed c>0. Let t_r solve K_Y'(t_r)=r. Existence and uniqueness here follow from the positive second derivative and (3) at fixed wide enough offsets about 2l: K_Y'(2l+b)=(e^b/2+o(1)) L/l. Thus

    t_r=2l+log(2c)+o(1),     K_Y(t_r)=r+o(r).

Chernoff gives log P(X>=r)<= -t_r r+r+o(r). For the reverse inequality use the exponential tilt at t_* with K_Y'(t_*)=r+r^(3/4). It lies within o(1) of t_r and has variance K_Y''(t_*)=(1+o(1))r by (3). Chebyshev gives tilted probability 1-o(1) to the interval (r,r+2 r^(3/4)), disregarding an endpoint if needed. Undo the tilt: the log probability is at least K_Y(t_*)-t_*(r+2 r^(3/4))+o(1)=-t_r r+r+o(r), since t_* r^(3/4)=o(r). This proves the common expansion. Substituting r=cL/l gives (1); substituting r=(L/(2l))(1+A/l) gives (2). No inferred normal density or non-lattice assumption is used.

## Local-law consequence

Write R for the random totient ratio product over all primes and R_Y for the product over p<=Y; equivalently -log R=-log R_Y+T_Y. For a fixed tolerance epsilon>0, truncate at

    Y = [L_e/(2 epsilon h log L_e)] (1+A/log L_e),
    L_e=log(1/(epsilon h)),  A>1/2.

The discarded part has P(T_Y>epsilon h)=o(h). Consequently, for any real a,b (including a,b moving with h), the interval probabilities in log coordinates satisfy

    P(-log R_Y in [a,b-epsilon h])-o(h)
       <= P(-log R in [a,b])
       <= P(-log R_Y in [a-epsilon h,b])+o(h),

taking the undersized interval as empty if necessary. In ratio coordinates |R-R_Y|<=T_Y gives the analogous one-sided comparison, since R<=R_Y. In particular, if all h-scale retained-atom windows eventually have vanishing total mass divided by h at the target (with any fixed constant enlargement), then the whole law has zero derivative there. Conversely, a positive finite derivative forces retained windows of comparable width to carry total mass of order h. Combined with Euler's deterministic support threshold, these windows can be restricted to at least log_2 log(1/h)-O(1) selected primes *below this shorter cutoff* outside o(h) probability. Quantifying their aggregate weight, rather than just the tail or the minimum support, is still needed for the full local law.

Three archive cross-checks: the [braid-arrangement localization note](https://github.com/eliottcassidy2000/math/commit/c397be932819171ef4af5516be9d2abcef76630a) suggested isolating one boundary stratum rather than estimating all ranges equally; the [factorial compound-Poisson experiment](https://github.com/eliottcassidy2000/math/commit/87bbe115cc1dec72fae65bbf0d8432b462cdde82) suggested comparing the first three cumulant rows, here with a controlled Bernoulli-to-Poisson error; the [E8 exponent-cascade sieve](https://github.com/eliottcassidy2000/math/commit/9a12a3814d96b3e3eb889892db1fa8066137b859) suggested checking the correction where two competing scales first coincide, here the A=1/2 threshold rather than only the leading half.
