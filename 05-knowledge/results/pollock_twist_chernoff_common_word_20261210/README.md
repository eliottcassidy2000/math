# The optimal test distinguishing the two Pollock twists

Although their [Shannon entropy and quadratic pressure agree](https://github.com/eliottcassidy2000/math/commit/d396feac082331e5aa9852892402316df78c3395), the two limiting Frobenius word laws can be distinguished exponentially well from a single word. Let P_0,P_1 be the positive and negative twist distributions on length-L observable words. With equal prior probabilities the optimal error is

    Θ(L^(−1/2) (sqrt(2)/3)^(L/3)).

For 0<s<1 their exact limiting Chernoff pressure is

    lim L^(−1) log Σ_w P_0(w)^s P_1(w)^(1−s)
       = (1/3) log R(s),

    R(s) = [(2/9)^s + (2/9)^(1−s)
           +(2/3)^s(1/3)^(1−s)+(1/3)^s(2/3)^(1−s)]/4.

The exponent in the optimal error is log(3/sqrt(2))/3 in natural units. This is the Frobenius model, not a claim of relative-error fidelity of the actual finite-field word laws at that scale.

## The two histories differ either everywhere or at every third site

Let y_i denote the first cubic's sign bit (one means transposition). In twist e, the second sign bit is e+y_(i−1)+y_(i+1) over F₂. The first bits are independent fair bits in the model. The local tables at fixed first/second bits are

    (0,0):  6:1/9, 3:2/9, 0:2/9, −3:4/9
    (0,1):  4:1/3, −2:2/3
    (1,0):  −2:1/3, 1:2/3
    (1,1):  0:1.

If two histories in opposite twists give the same word, put d_i=y_i^0+y_i^1. If d_i=0, the table forces equal second signs. If d_i=1, the common output must be 0 or −2, and the second signs are opposite. The second sign difference is also 1+d_(i−1)+d_(i+1). Therefore

    d_(i+1) = 1+d_i+d_(i−1).

Of the four initial states, one gives the constant-one history and three give the phases of 001. Conversely these are exactly the difference histories having at least one common symbol at each site for any underlying first-bit history. This relation is the source of the one-third exponent.

## Hellinger and optimal error, including the power of L

An observed word has at most four histories in each twist by the two-boundary-bit decoder. Thus for each s∈(0,1), the observed Chernoff sum is within a fixed factor of the sum over pairs of compatible histories spelling the same word: concavity of x^s on each fiber, and the bounded fiber size, give both inequalities. The same fixed-factor comparison works for the overlap Σ min(P_0,P_1). In fact the minimum of two total masses is at most four times the largest paired minimum, and each paired minimum is bounded by the minimum of the totals.

At a site with d_i=0 the sum of local pair weights is 1. At a site with d_i=1 there is one common symbol, with weight one of the four terms in 4R(s). The four cases correspond to the fair bits (y_i^0,y_(i−1)^0+y_(i+1)^0). For each 001 phase, these active triples are disjoint, so the resolved pair sum for that phase is **exactly** R(s)^n, where n is its number of active sites. For the constant-one history choose one such disjoint family and bound every extra factor by c_s<1, the maximum of the four local weights. Its contribution is therefore exponentially smaller. It follows that the displayed pressure is exact. R(s) is symmetric and strictly convex, with R(1/2)=sqrt(2)/3.

For the optimal error use the identity min(a,b)=sqrt(ab) exp(−|log(a/b)|/2). At s=1/2 all four active weights are sqrt(2)/3, so under the normalized tilted pair law the active triples still give independent equally likely cases. All inactive factors cancel in the likelihood ratio. Thus for a 001 phase the overlap of the resolved laws is

    (sqrt(2)/3)^n · E exp(−|S_n|/2),

where S_n is the sum of iid variables taking ±log(9/2), ±log 2, all with probability 1/4. This expectation is Θ(n^(−1/2)). To verify it without an arithmetic local limit theorem, condition on which terms have magnitude log 2. Except for exponentially small probability their number lies between n/3 and 2n/3. Given all larger terms, the remaining binomial signed sum has maximal atom O(n^(−1/2)); summing the exponential weight over its evenly spaced lattice gives the upper bound. For the lower bound, the sum of larger terms has magnitude O(sqrt(n)) on a fixed positive fraction by its bounded variance. Then a central binomial atom of the smaller terms lies within log 2 of its negative, with probability Ω(n^(−1/2)) by Stirling. This gives the bound. The constant-one contribution is exponentially smaller even for overlap (use the Hellinger upper bound). Returning to the observable via the bounded fiber comparison proves the full error estimate.

The calculation separates two phenomena: the single-law pressure differs only at cubic order around its Shannon point, while the comparison of the two laws is controlled by a hard compatibility rule. At most one third of the positions need pay a likelihood penalty in the dominant shared histories.
