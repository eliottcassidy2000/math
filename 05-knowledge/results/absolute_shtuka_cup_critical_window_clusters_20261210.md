# Critical-window clusters of mutually cup-zero spaces

December 10, 2026. This continues [Kaczynski's sharp entropy threshold](https://github.com/eliottcassidy2000/math/commit/1c2b9e3b234f33f87ae08ead8a8a0e27d77893cd), not the ordinary cup-rank statistic. Let A have independent uniform entries over F_q for fixed q (the diagonal is irrelevant). For a d-space W with coordinate support S, call W a witness if A_SS agrees on W with a diagonal D. This D is unique. Call W *isolated* if ker(A_SS-D)=W. Write X and Y for the total and isolated counts. The cubic interpretation uses q=3 and the iterated conductor limit, not a simultaneous bound on conductor sizes.

Let C_q=prod_(j≥1)(1-q^(-j))^(-1), and lambda_n=C_q (q+1)^n q^(-d²). In the critical window d²=n log_q(q+1)+O(1),

    E X = lambda_n + o(1),  E Y = lambda_n + o(1),
    E[X(X-1)] = lambda_n² + (C_q-1) lambda_n + o(1),
    E[Y(Y-1)] = lambda_n² + o(1),
    P(X differs from Y) = O_q(q^(-d)).

Thus the raw second factorial moment has a nonvanishing excess, even though the boards responsible for it are rare. Counting exact kernels instead of all subspaces in them removes that excess. In particular P(X>0)≥lambda_n/(1+lambda_n)-o(1). This is not a Poisson limit theorem.

## Marginals and overlap

The probability for W is q^(-|S|(d-1)): each active row imposes d-1 conditions. For fixed |S|=s linear in n the full-support fraction among d-spaces is 1-O_q(n q^(-d)), by a coordinate-hyperplane union bound. The Gaussian coefficient is (C_q+o(1))q^(d(s-d)) there, with a constant upper bound of that form everywhere. The sum outside a fixed-width linear band about nq/(q+1) is exponentially small by the binomial tail. This gives the X mean. Conditional on the witness with specified diagonal, A_SS-D induces a uniformly random s by (s-d) matrix on F_q^S/W, so its failure of injectivity has probability at most q^(-d)/(q-1). This proves the Y mean and the probability claim by Markov.

For a second witness U with support T, put R=W ∩ U, r=dim R, m=|S ∩ T|, b=|supp R|. The joint probability divided by the product of marginals is q^(mr-b). Indeed, shared rows impose r repeated constraints for fixed diagonals, and the diagonal prescriptions must match precisely on the b coordinates of R. This can also be read without diagonals: each row imposes linear annihilation on W intersect ker(e_i) if i is active; the two row constraint spaces intersect in R intersect ker(e_i). Rows without both active masks share no constraints.

Here is an explicit global bound that also tracks the exceptional masks. For fixed S,T,R the weighted count of pairs containing R is at most a constant times

    q^(|S|+|T|-2d²) q^(-r(|S|+|T|-2d)).

This is the Gaussian count of extensions in each support times the marginal probabilities; it remains an upper bound if full support is imposed or there are no extensions. Multiply by the correlation ratio and sum over R using r-by-n basis matrices divided by |GL_r(F_q)| ≥ C_q^(-1)q^(r²). The rank restriction can be dropped for the upper bound. After extracting (q+1)^(2n)q^(-2d²), the coordinate sum is A_r^n with

    A_r=(1+q^(1-r))/(q+1).

Indeed the four support-mask states 00,10,01,11 have respective weights proportional to 1,q,q,q² before intersection factors. A zero basis column gives numerator 1+(2q+q²)q^(-r). A nonzero column requires state 11, each with numerator q^(1-r); there are q^r-1 such columns. Divide their sum by (q+1)². Thus the normalized contribution for exact r is O_q(q^(2dr-r²) A_r^n), by overcounting pairs containing the indicated R only in this upper bound.

Call a coordinate bad if it has state 10, 01, or has state 11 and zero basis column. These are exactly the ways to miss S=T=supp R. Its weight among the single-coordinate sum is O_q(q^(-r)), so the same bound for pairs with any bad coordinate has another factor O_q(n q^(-r)). For 1≤r<3 log_q n, A_r≤2/(q+1)<1 and 2dr=O(sqrt(n) log n), giving o(1) total. For r≥3 log_q n, A_r^n=(1+o(1))(q+1)^(-n), uniformly. The critical balance and sum of q^(-(d-r)²) then show that the bad-coordinate contribution is o(1). For pairs with r=0, the joint law is independent. Under the product of the marginal weights, the masks are asymptotically independent Bernoulli q/(q+1) masks in total variation, by the uniform Gaussian estimate in the linear band. With probability 1-o(1), both |S minus T| and |T minus S| are linear in n, and W intersects F_q^T trivially, as does U with F_q^S. For example, for a uniform d-space on S the expected number of its nonzero vectors in F_q^(S ∩ T) is at most O_q(q^(d-|S minus T|)); conditioning on full support costs 1+o(1). In particular r=0 contributes lambda_n²+o(1). The same contribution holds for isolated pairs: fixing the two compatible diagonals, the condition on U imposes no marginal restriction on A_SS beyond the W condition, since U intersects F_q^S trivially, and vice versa. Each exact-kernel failure is therefore O_q(q^(-d)) under this joint conditioning.

## The explicit cluster contribution

All nonnegligible intersecting distinct pairs now have S=T=supp R. Put k=d-r≥1. The common diagonal is forced, so such pairs cannot both be isolated. For each fixed k and each s in the linear band, the expected number of partners per witness is asymptotic, uniformly in s, to

    [d choose k]_q [s-d choose k]_q q^(k²) q^(-sk)
       → q^(-k²) / prod_(j=1)^k (1-q^(-j))².

The first factor chooses R in W, the second chooses the image of U in the quotient by W, and q^(k²) chooses the lift modulo R. A uniform R inside a uniform W is a uniform (d-k)-space before conditioning W to full support; the probability that R misses a coordinate is O_q(n q^(-(d-k))), so the restriction on R changes the aggregate by o(1) for fixed k. The probability q^(-sk) is the cost of extending the original diagonal equation from W to W+U. The Gaussian bounds give a uniform O_q(q^(-k²)) majorant, also for masks outside the band. Summing k proves the factorial moment formula: the Durfee-square decomposition of an ordinary partition says that the sum over k≥0 of q^(-k²)/prod_(j≤k)(1-q^(-j))² is C_q. At q=3 the excess coefficient is 0.7853123419985... . The r=0 isolated contribution and the o(1) bound for all other eligible pairs give the stated isolated factorial moment. Apply the second-moment inequality to Y for the probability lower bound.

The finite replay below counts all 729 off-diagonal boards at n=3, d=2, q=3; it gives sums X=297 and X(X-1)=324 (a small-order check, not an asymptotic estimate):

~~~python
from itertools import product
V = [v for v in product(range(3), repeat=3) if any(v)]
normals = [v for v in V if next(filter(bool, v)) == 1]
planes = [[w for w in V if sum(a*b for a,b in zip(v,w)) % 3 == 0]
          for v in normals]
arcs = [(i,j) for i in range(3) for j in range(3) if i!=j]
total = pairs = 0
for code in product(range(3), repeat=6):
    A = [[0]*3 for _ in range(3)]
    for (i,j), v in zip(arcs,code):
        A[i][j] = v
    X = sum(all(any(all((sum(a*b for a,b in zip(A[i],w))-c*w[i]) % 3 == 0
                        for w in W) for c in range(3)) for i in range(3))
            for W in planes)
    total += X
    pairs += X*(X-1)
assert (total,pairs) == (297,324)
~~~
