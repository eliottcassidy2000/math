# The near-top tournament shell count has a nonconstant periodic leading factor

**Proved for the limiting shell spectrum.** The [fixed-hub digit theorem](https://github.com/eliottcassidy2000/math/commit/0def98a725b98323e0961bd580b2b34d128531f0) gives a power-law order for the number of distinct normalized Hamilton-path deficit levels. There is no constant leading coefficient: it is a nonconstant function of the fractional part of log to base (h+1)/h. The profile is explicit, continuous, and has a power-saving error, uniformly in that fractional part. Nonconstancy follows from a Mellin transform on the classical zeta nonvanishing line.

## Precise count

Fix h≥2, set beta=(h+1)/h, D=2h+1, and gamma=log(D)/log(beta). In the normalization of the digit theorem the shell weights have the form

    u_j = A beta^j − B beta^(−j),

where (A,B)=(1/h,1/(h+1)) for even spine lengths, and (A,B)=(beta,beta^(−1)) for odd lengths. All weights are positive, and every distinct finite digit list d_j∈{0,...,D−1} gives a distinct level. Let N(C) count these levels up to C, including zero. Put x=(C/A)/beta^J with J=floor(log_beta(C/A)), so 1≤x<beta. If

    S = sum_(r≥0) U_r beta^(−r),   U_r independent uniform on {0,...,D−1},
    F(y) = Pr(S≤y),

then for every integer k such that beta^k>D, with alpha=gamma/k,

    N(C) = (C/A)^gamma [ D x^(−gamma) F(x) + O_h,k(C^(−alpha)) ].

The bracket's main term is strictly positive and extends continuously across x=1 and x=beta, since F(beta)=D F(1). Neither parity changes its shape, only its scale A.

## Count by reversing the occupied spectrum

Uniformly for x<beta and J large, no shell beyond J+1 can occur: u_(J+2)>A beta^J x. Allow all digits through J+1, so N(C) is D^(J+2) times the probability that their weighted sum is at most C. After division by A beta^(J+1), and reversing the independent digits, this finite sum can be coupled with S with error O_h(beta^(−J)). The omitted geometric tail costs this much. The entire correction term from B beta^(−j) is bounded before division, so costs the same order. The threshold on S is x/beta.

For a concrete continuity bound, condition on all digit positions except multiples of k. The remaining independent digits have ratio rho=beta^(−k)<1/D. Their distinct prefixes of length r give disjoint tail intervals separated by at least a fixed positive multiple of rho^(r−1), since (D−1)rho/(1−rho)<1. Each interval has conditional probability D^(−r). It follows that the probability of an interval of length epsilon is O_h,k(epsilon^alpha), uniformly even after removing the conditioning. This yields the stated error and in particular atomlessness. For 0≤y<1, only U_0=0 contributes, so F(y)=F(beta y)/D, also valid at y=1 by atomlessness. Taking y=x/beta and rearranging gives the formula.

## Why the factor is not constant

Suppose x^(−gamma)F(x) were constant on [1,beta]. The relation for y≤1 would extend the exact power law F(y)=c y^gamma all the way down to zero. For the Laplace transform L(s)=E exp(−sS), that implies

    s L'(s)/L(s) → −gamma.

Indeed integrate against F using L(s)=s integral exp(−sx) F(x) dx; below a fixed positive cutoff this is the power-law integral, and the omitted tail and its derivative are exponentially small.

Independence gives a second expression:

    L(s) = product_(j≥0) (1−exp(−D s beta^(−j))) /
                         (D(1−exp(−s beta^(−j)))).
    s L'(s)/L(s) = sum_(j≥0) h(s beta^(−j)),
    h(y) = D y/(exp(D y)−1) − y/(exp(y)−1).

The sums can be differentiated locally uniformly, since h(y)=O(y) at zero and decays exponentially at infinity. At s=z beta^J they converge to the continuous log-periodic function sum_(q∈Z) h(z beta^q). Its Fourier coefficient at nonzero frequency k, with tau=2 pi k/log(beta), is

    (D^(i tau)−1) Gamma(1−i tau) zeta(1−i tau) / log(beta).

To get it, integrate the periodization over one log period, unfolding to the Mellin integral for h. For Re(v)>0, integrate the two summands separately using the [gamma–zeta integral](https://dlmf.nist.gov/25.5.E1), obtaining (D^(−v)−1) Gamma(1+v) zeta(1+v). Because the difference is O(y) at zero, continue to v=−i tau. Each coefficient displayed is nonzero. Gamma has no zeros, [zeta does not vanish on Re(s)=1](https://dlmf.nist.gov/25.10), and D^(i tau)=1 would make D a rational power of the noninteger rational beta: after clearing rational exponents, a positive power of beta would be an integer. Since h and h+1 are coprime and h≥2, this is impossible. The periodization therefore cannot be the constant −gamma, a contradiction.

This result counts **leading shell addresses**. At finite spine length, one address may split into multiple integer Hamilton path counts from smaller comparison scales. The result does not count those splittings, and it is not the full Chan–Pak selector.
