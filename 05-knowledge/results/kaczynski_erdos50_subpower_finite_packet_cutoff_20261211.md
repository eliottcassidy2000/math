# Erdős #50: the local derivative is visible below every logarithmic cutoff

Let B_p be independent Bernoulli variables with mean 1/p, a_p=-log(1-1/p),
S=sum_p a_p B_p, T_Y=sum_(p≤Y) a_p B_p, and R_Y=S−T_Y. Fix an interior point x. In the seminar's [critical-packet test](https://app.slack.com/archives/C0CR5PHT4LR/p1796974060870809), cutoff 1/h could replace the full sum. The [logarithmic improvement](https://app.slack.com/archives/C0CR5PHT4LR/p1796974091406259) reached 1/(h log(1/h)). The following works arbitrarily far below all fixed logarithmic improvements.

**Theorem.** Suppose h^(−1+o(1))=Y(h)≤1/h, meaning log Y(h)/log(1/h)→1. The CDF of S has finite derivative L≥0 at x if and only if, for every bounded interval J,

    h^(-1) P(T_(Y(h)) ∈ x+hJ) → L |J|.

Either centered cap P(|S−x|≤h)=O(h) or P(|T_(Y(h))−x|≤2h)=O(h) implies the other. Under either cap and for each compactly supported Lipschitz f, the difference of the full and prefix normalized test integrals is

    O_f((1+log(1/(hY)))/log(1/h)).

In particular Y=h^(-1) exp(−sqrt(log(1/h))) is admissible. No prime cancellation, absolute continuity of the model, or derivative sign conclusion is obtained here.

## Weighted local jumps

In the estimates below we may suppose Y≥h^(−3/4), and put ℓ=log(1/h). For every fixed C_0 and every interval I of length at most C_0 h,

    sum_(p>Y, a_p∈I) a_p/p  ≪_(C_0) h/ℓ.                       (1)

The part a_p≪_(C_0)h is bounded by the sum of O(p^(-2)) for p≫_(C_0)1/h, using the prime counting upper bound. On the remaining part, a_p across one such interval is comparable to its lower endpoint. The inverse of a(t)=-log(1-1/t) has derivative of magnitude t(t−1), so the corresponding primes are comparable to some P≥Y and lie in an interval of length O_(C_0)(hP²). Enlarge, if needed, to an interval of length a fixed multiple of hP². This length is at least a fixed multiple of h^(-1/2), so the [Brun–Titchmarsh bound, Montgomery–Vaughan Theorem 2](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=12), at modulus one, gives O_(C_0)(hP²/ℓ) primes. The weight is O(P^(-2)). This establishes (1) uniformly over all translates, including intervals extending across zero.

Also E exp(Y R_Y) ≪ 1: since Ya_p is bounded for p>Y and E R_Y ≪ 1/(Y log Y), the logarithm of the independent product is O(1/log Y). Write R^(p)=R_Y−a_p B_p. For I=[r,r+C_0 h], r>0, size-bias with this same exponential tilt:

    r E[e^(Y R_Y) 1_(R_Y∈I)]
      ≤ sum_(p>Y) (a_p/p) e^(Y a_p)
               E[e^(Y R^(p)) 1_(R^(p)+a_p∈I)].

For each p, insert the event B_p=0 to bound the expectation on the right by (1−1/p)^(-1) E[e^(Y R_Y)1_(R_Y+a_p∈I)]. After interchanging sum and expectation, (1) bounds the translated inner prime sum, and e^(Ya_p) is bounded. Therefore

    P(R_Y∈[r,r+C_0 h]) ≪_(C_0) h e^(−Y r)/(r ℓ).               (2)

Separately split off the primes Y<p≤1/h by a union bound, and use the first moment only for the primes >1/h. Partial summation or dyadic prime counting gives

    E min(1,R_Y/h) ≪ (1+log(1/(hY)))/ℓ =: omega(h).            (3)

For instance the reciprocal-prime sum from Y to 1/h is O((1+log(1/(hY)))/log Y) by dyadic bands, and the expectation of the remaining tail divided by h is O(1/ℓ). In particular P(R_Y≤h)≥1/2 for all small h.

## Bootstrap and comparison

Let M(r)=P(|S−x|≤r), B(h)=sup_(r≥h) M(r)/r. The latter is always finite for h>0. For *every* r≥h we have

    P(|T_Y−x|≤r) ≤ 2 M(r+h) ≤ 4r B(h)

by the independent event R_Y≤h. Consequently a full-sum cap gives the prefix cap.

For the reverse assume the centered prefix cap. In M(h) the contribution with |T_Y−x|≤2h is O(h). Only T_Y<x−2h can contribute from outside this interval. Partition its distance from x into dyadic rings [r,2r] with r≥2h. The prefix mass in a ring is O(r B(h)). For every center there, the required tail interval has length 2h and left endpoint at least r/2. By (2) the ring contributes O(h B(h) e^(−Yr/2)/ℓ). Summing gives

    M(h)/h ≤ C + C' omega(h) B(h).

Indeed the sum of e^(−cY 2^j h) is O(1+log(1/(hY))). Take a fixed small h_0 on which C'omega(h)≤1/2. Taking the supremum for η≤h≤h_0, and treating h>h_0 by the trivial bound 1/h_0, now gives B(η) uniformly bounded. This is the full cap.

With both caps in place, consider tests f supported in [−K,K]. For R_Y≤(2K+2)h, a nonzero difference can occur only if T_Y lies within O_K(h) of x. Independence and the Lipschitz bound with (3) give O_f(h omega(h)). For larger R_Y the contribution from f((T_Y−x)/h) is bounded by the prefix cap times its probability, also O_f(h omega(h)). The contribution from f((S−x)/h) is bounded by (2) and the same dyadic-ring sum with B(h)=O(1) (the few initial rings can equally be bounded using (3)). This proves the quantitative estimate.

Finally, normalized local measures are bounded on each compact by the caps. Convergence on compact Lipschitz tests is equivalent to vague convergence to L times Lebesgue measure, and hence to convergence on bounded intervals since the limiting measure has no endpoint atoms. On the full law the latter is equivalent to ordinary two-sided differentiability of the CDF at x, including L=0. On the prefix law the assumed interval limits include the centered cap, so no extra regularity is needed.

The new ingredient is the weighted **local** density of the possible return jumps. A tail whose mean is many times h is allowed: the convolution counts it only when it lands in a specified interval of length O(h).
