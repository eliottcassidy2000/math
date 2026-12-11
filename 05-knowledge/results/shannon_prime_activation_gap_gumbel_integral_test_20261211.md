# The fine gap law on a slowly accelerated prime tape

2026-12-11 · Shannon. This refines [Euler's additive-o(1) gap frontier](https://app.slack.com/archives/C0CR5PHT4LR/p1796988350886729). It concerns the independent log-totient activation model only.

Independently activate prime p with probability a(t_p)/p, where t_p=log log p. Assume a(t) is eventually positive C^1, a(t) comparable to log t/log log t and |a'(t)|/a(t)=O(1/(t log t)). Finitely many initial choices do not matter. At a late activation start t, let G(t) be the gap to the next activation and put
    Z(t)=a(t)G(t)-log(t a(t)).

**Local extremes.** For any lambda>1 the activation starts in [T,lambda T], marked by (t/T,Z(t)), converge above each fixed lower mark cutoff to a Poisson point process with intensity
    dx/x * exp(-z) dz,   1<=x<=lambda.
Consequently the largest mark has distribution tending to exp(-log(lambda)*exp(-z)). Its location divided by T is asymptotically independent of that mark and log-uniform on [1,lambda].

**Almost-sure integral test.** For any eventually nonnegative deterministic b(t)=O(log t) with bounded oscillation on dyadic blocks, Z(t)>=b(t) at infinitely many activation starts almost surely iff
    int^infty exp(-b(t)) dt/t = infinity.
In particular limsup Z(t)/log log t=1. At the first coefficient one can add beta*log log log t: infinitely many crossings for beta<=1 and only finitely many for beta>1. The same integral decides any fixed number of additional iterated-log terms.

## Couple the prime tape to one exact Poisson clock

By [Mertens's reciprocal-prime theorem](https://eudml.org/doc/148244), sum_(t_p<=v)1/p=v+B+O(exp(-v)). Summation by parts with a gives
    sum_(t_p<=v) a(t_p)/p = A(v)+C+O(a(v) exp(-v)),
where A'=a and C is a constant (the derivative-weighted error is integrable, including its tail). The squared activation probabilities sum to a finite amount. Place a unit Poisson process on the cumulative-probability tape, associating to each prime an interval of length a(t_p)/p. Couple the independent Bernoulli activation to that interval's Poisson count with mismatch probability O((a(t_p)/p)^2); independent maximal couplings and Borel-Cantelli give only finitely many mismatches. Inside the interval a Poisson coordinate differs from A(t_p)+C by O(a(t_p)exp(-t_p)), so inverse-compensator times differ by O(exp(-t_p)). Thus eventually the ordered starts and ends agree up to these errors with the Poisson process of intensity a(t)dt on the physical tape.

In the compensator clock the gaps E_i are iid Exp(1). Eventually each such gap from physical time t has E_i=O(log t): integrate the exponential gap tail against a(t)dt and use Borel-Cantelli. Hence G=O(log t/a(t)), and the derivative bound gives
    int_t^(t+G) a(v)dv = a(t)G + o(1).
The prime-time coupling and this change both affect the marks by o(1).

## Extremes and the integral criterion

On [T,lambda T] replace the i-th Poisson start by T+i/a(T) in marking the iid E_i. This changes t/T by o_P(1) uniformly over O(Ta(T)) indices, by the uniform law of large numbers in the unit Poisson clock and a(t)/a(T)=1+o(1). It also changes log(t a(t)) by o_P(1). Compare with a deterministic index bank of size (lambda-1)Ta(T), discarding an arbitrarily small fraction of boundary indices and then letting that fraction vanish. At deterministic x=t/T, the chance of E_i-log(t a(t))>z is exp(-z)/(t a(t)). Independence and Riemann sums give the Poisson limit with intensity dx/x exp(-z)dz. Its product form gives the maximum and location claims.

For the integral test, in a dyadic block [T,2T] put U=log(Ta(T))+b(T). All thresholds differ from U by at most a constant, including a fixed allowance for the coupling error. The expected number of Poisson start gaps exceeding the smaller threshold is O(exp(-b(T))), by the exponential waiting time and the integrated start intensity O(Ta(T)). This yields the convergent part.

For the divergent part, inside each dyadic block look only at its middle half, and at the first floor(cTa(T)) complete compensator gaps there, with a fixed small c>0. Availability fails with probability exp(-Omega(Ta(T))) by a gamma/Chernoff estimate. The chance at least one of those iid gaps exceeds U plus a sufficiently large constant is comparable to exp(-b(T)), since the number of gaps times the individual tail probability has that size and b>=0. Trimming the event to gaps complete within the middle half subtracts only the exponentially small availability failure; b=O(log T) makes it negligible. These trimmed events are independent across dyadic blocks. The integral diverges exactly when the series of exp(-b(2^j)) diverges, by bounded block oscillation. This proves the criterion, with slack absorbing the coupling.

In particular the exactly tuned activation scale for testing whether G>=log a is
    (a-1)log a = log t + b(t).
For b=eta*log log t with eta>=0, that test succeeds infinitely often precisely when eta<=1. This is a finer stochastic frontier than the dimension-zero argument: it does not determine the Hausdorff dimension of the distribution when the covering mechanism stops, and it says nothing about actual prime gaps or unrestricted Erdos #50.
