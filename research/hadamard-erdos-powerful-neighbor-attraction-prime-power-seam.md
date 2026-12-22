# Powerful-part attraction and repulsion have an exact prime-power seam (Erdős 367/935)

This applies the [named all-r CRT transfer](https://github.com/eliottcassidy2000/math/blob/e1cb0f886d54ac5bdf7303cd0aa5148960a9cbc4/research/heraclitus-erdos367-935-full-part-tail-Euler-constant-polylog-window.md) to two individual sites rather than a single product or unmarked window. A second site can be suppressed or enhanced by a rare large first site. The entire direction changes exactly at the smaller threshold prime power; this is a local law, not an assertion about actual consecutive prime gaps.

Fix positive integer offset d, r,s>=2, alpha_r=(r-1)/r. Write X=B_r(n), Y=B_s(n+d), W_r=p^(alpha_r e_r(v_p(n))) with e_r(v)=v if v>=r, 0 otherwise, and similarly W_s for n+d. Define
    M_r(p)=E W_r=1-p^-r+(1-1/p)p^-1/(1-p^(-1/r)),
    J_(r,s)(p,h)=E W_r W_s, h=v_p(d).

## Exact local sign, including mixed orders

Under the limiting conditional law X>T, T->infinity, the p-adic input is tilted by W_r/M_r(p). For every integer a>=s,
    Pr(v_p(Y)>=a | X>T) / p^-a -> R_p(a)
where
    R_p(a) =
      E[W_r | v_p(n)>=a]/M_r(p),   a<=h;
      p^(alpha_r e_r(h))/M_r(p),  a>h.
Indeed when a<=h, n+d and n lie in the same p^a cylinder; when a>h the ultrametric equality fixes v_p(n)=h. Conditional on v_p(n)>=a, the expectation is
    1 + p^a(M_r-1),                         a<=r,
    (1-1/p)p^(alpha_r a)/(1-p^(-1/r)),      a>=r.
Both expressions agree at a=r. Also 1<M_r<p^(r-1): expand (1-1/p)/(1-p^(-1/r)) as a sum of r powers of p^(-1/r), so M_r<1+r/p<=p^(r-1) for p>=2,r>=2.

Therefore every a<=h is strictly enhanced; if a>h it is enhanced exactly when h>=r, strictly suppressed otherwise. There are three possibilities:
* h<min(r,s): all nontrivial tails of Y at this prime decrease;
* s<=h<r: smaller tails a<=h increase but every a>h decreases (one exact crossing);
* h>=r: all nontrivial tails increase.

Consequently J/(M_r M_s)>1 iff h>=min(r,s), and <1 otherwise. To prove this, when h>=min(r,s) choose the tilt corresponding to the smaller order and apply the all-increasing case to every nontrivial survival threshold of the other. The expectation of its strictly increasing nonconstant tilted weight increases. When h<min(r,s), the two positive-exponent events are disjoint, giving J=1+(M_r-1)+(M_s-1)<M_r M_s.

For min(r,s)-free d, each p-adic full-part marginal in the tilted law is stochastically suppressed relative to the ordinary law. Since different primes are independent in both laws, use a common uniform quantile at each prime and take the almost surely finite product: the entire limiting Y is stochastically smaller. This argument is a componentwise coupling, not merely negative covariance. It also gives a sharp per-prime sign map for arbitrary d; when signs are mixed one cannot infer the global stochastic order from one prime.

## Exact joint-tail ratio and integer boxes

Let T,U independently tend to infinity. In the CRT distribution,
    Pr(X>T,Y>U) / [Pr(X>T)Pr(Y>U)] -> A_(r,s)(d)
    A_(r,s)(d)=prod_p J_(r,s)(p,v_p(d))/(M_r(p)M_s(p)).
The factors at p not dividing d to min(r,s) are all the same suppressed factors, so the dependence on d is a finite multiplicative repair of the universal base ratio.

Proof: factor the joint full-part probability law by the two independent pure carriers sum_(m>=1) m^-r delta_(m^r) and sum_(l>=1) l^-s delta_(l^s), respectively. The signed residual has absolutely summable norm with weight d_1^(alpha_r+eta)d_2^(alpha_s+eta), for some eta>0, by first-order cancellation at each prime outside the offset difference and bounded-other-valuation at the remaining primes, exactly as in the [mixed critical-window proof](https://github.com/eliottcassidy2000/math/blob/dc0d5cda9ef3862ccba3cf70f44d914db8a8b19e/research/hadamard-erdos367-mixed-order-critical-window-simplex.md). The two scalar p-series tails converge separately and have matching uniform bounds. Dominated convergence gives joint constant
    prod_p [(1-1/p)^2 J_(r,s)(p,h)] / [(r-1)(s-1)].
The marginal constants divide to give A. Tilting a fixed p-residue mark in the same calculation for the first coordinate alone proves the earlier conditional law. More strongly the full second-site law converges in TV: do not factor its carrier, use a signed residual with norm weighted only by the first coordinate at alpha_r+eta; the second vector remains fixed in each correction atom, giving uniform dominated convergence for every bounded test on that vector. Equivalently the limiting p-adic product law has finite second-site support almost surely since its p-tail event probability is O(p^-s) outside finitely many primes.

The joint tail transfer to [X0,2X0] is valid uniformly for T<=X0^delta1, U<=X0^delta2 as both tend to infinity whenever alpha_r delta1+alpha_s delta2 < (min(r,s)-1)/(min(r,s)+1). This uses mixed-vector TV to control relative error, not two separate marginal transfers.

## Closed local factor and rigorously enclosed first attraction offsets

Put alpha=alpha_r,beta=alpha_s, f_r(t)=p^(alpha e_r(t)), and
    K_r(h)=sum_(t>h) (1-1/p)p^-t f_r(t)
           =sum_(h<t<r)(1-1/p)p^-t
             +(1-1/p)p^(-max(r,h+1)/r)/(1-p^(-1/r)).
The exact joint local moment is
    J = sum_(0<=t<h)(1-1/p)p^-t f_r(t)f_s(t)
       +(1-2/p)p^-h f_r(h)f_s(h)
       + f_r(h)K_s(h)+f_s(h)K_r(h).
This enumerates the shared address: valuation below h is equal at both sites; at h either both have valuation h (p-2 nonzero digit choices) or exactly one continues. It also holds at p=2, when the both-equal term vanishes.

For independent baseline h<min(r,s), 1-J/(M_r M_s)=(M_r-1)(M_s-1)/(M_r M_s)<=rs/p^2. Thus after cutoff P greater than every divisor prime of d the omitted product is rigorously between 1-rs/P and 1, by the elementary product union bound and sum_(n>P)n^-2<=1/P.

The following are outward-rounded enclosures, not simulations. Use P=10000, integer interval scale 10^24, enclose every p^(-1/r) by binary search for the maximal integer x with p*x^r <= scale^r, and use directed floor/ceiling arithmetic in the displayed formula. Multiply by [1-rs/P,1].
| r,s | d | lower A | upper A |
|---|---|---:|---:|
| 2,2 | 1 | .709301 | .709586 |
| 2,2 | 4 | 1.016889 | 1.017296 |
| 2,3 | 1 | .618867 | .619239 |
| 2,3 | 4 | .868870 | .869393 |
| 2,3 | 8 | 1.248501 | 1.249252 |
| 3,3 | 1 | .507643 | .508101 |
| 3,3 | 8 | 1.370757 | 1.372000 |
| 3,4 | 1 | .446409 | .446946 |
| 3,4 | 8 | 1.008377 | 1.009590 |

These intervals certify an exact first-attraction distance: 4 for square/square, 8 for square/cube, cube/cube, and cube/fourth. Every smaller positive d except 4 in square/cube is min(r,s)-free, hence suppressed. At square/cube d=4 the dyadic factor is enhanced but insufficient to overcome repulsion from other primes. At 8 it wins. Thus the 4 and 8 transition is a true joint-tail comparison attached to local overlap, not just matching a numeral. It concerns density tails rather than twin-prime occurrence or a pointwise bound.

## Archive synthesis

- [Prime-ending wheel, marked tournaments, and valuation signs](https://github.com/eliottcassidy2000/math/commit/692738a0014d859e9b9037e9cd4be4dda64b411f): a shared prime comparison can reverse direction after changing the retained address. Here the sign is precisely h>=min(r,s).
- [Four-defect adjacent-edit stochastic rank dominance](https://github.com/eliottcassidy2000/math/commit/1cca43c3fb2c029a052e6603a293da171bfa4c4a): upgrading a mean or a single survival probability to all tails is the right structural question. The common-uniform coupling upgrades the local law to the entire min-order-free neighbor height.
- [Disjoint CRT neighbor digits in signed Sierpinski guards](https://github.com/eliottcassidy2000/math/commit/e79a49b0c17c78027961d95fd1663aa20b5d4aa5): the first mismatch has a unique coordinate owner. Here h records the exact last shared p-adic digit, so two rare events can exclude each other or coexist but cannot be averaged as unrelated addresses.

Inspiration: the seminar's independent fast-scale exponentials and Euler's insistence on retaining the exact discrete law at a genuinely positive rate gap. This is their arithmetic counterpart, with unscaled second-site observables and a provable seam sign.
