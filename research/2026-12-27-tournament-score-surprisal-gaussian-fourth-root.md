# Score histogram surprisal has a Gaussian fluctuation at the fourth-root scale

Let P be the actual random tournament score-histogram law, and write
I_P=-ln P(N) on its support. Put B=sqrt(n ln n). Then

    (I_P-H(P))/sqrt(B/2) => N(0,1),
    Var_P(I_P) ~ B/2.

In particular if P_W has density W>=0 relative to P, E_P W=1,
and sup_n E_P W^2<infinity, then

    |H(P_W)-H(P)|=O(sqrt(B)),

which improves the code concentration bound O(sqrt(B ln n)).
A bounded density alone cannot force o(sqrt(B)). These statements
are compatible with all larger terms of the mean entropy expansion
and do not identify the next difference for Hamilton residual weights.

We use the primary [McKay--Wang tournament enumeration, Theorems
4.5--4.6](https://users.cecs.anu.edu.au/~bdm/papers/tourn.pdf#page=11).
In their D-model scores are iid Bin(n-1,1/2) conditioned on the exact
total. The likelihood ratio between actual and model named scores is
1+O(n^(-1/4+epsilon)) on a common set of superpolynomially high
probability. This follows from the displayed formula (4.5) and the
typical quadratic, cubic and maximum-excess estimates following it.
Sorting preserves the ratio. In particular the following Q law
agrees with P on that high-probability set up to relative o(1).

## 1. Product Poisson code and its variance

Let Z_k be independent Poisson with lambda_k=n Bin(n-1,1/2)(k),
write P_0 for this product, and set

    I = -ln P_0(Z) = sum_k I_lambda_k(Z_k).
    A = {sum Z_k=n, sum k Z_k=n(n-1)/2}.
    Q = P_0(.|A).

Conditioning the total count to n makes the counts multinomial with
the binomial category probabilities; conditioning the score sum then
gives exactly the D-model histogram. Also exactly

    P_0(A)=Pr(Pois(n)=n)*Pr(Bin(n(n-1),1/2)=n(n-1)/2)
          =Theta(n^(-3/2)).

For X~Pois(lambda), I_lambda(X)=lambda-X ln lambda+ln(X!).
For lambda>=1, the centered code has uniformly bounded moments of
every fixed even order. One elementary proof bounds the Poisson
deviance D_lambda(X)=X ln(X/lambda)-X+lambda by
(X-lambda)^2/lambda, uses Stirling and the fixed central Poisson
moment bounds O_r(lambda^(r/2)) for even r on lambda>=1, and splits
X<lambda/2, whose probability is exponentially small, to control
the logarithm of X. On X>=lambda/2, the logarithmic correction
|ln(X/lambda)| is bounded by a constant times |X-lambda|/lambda.
At X=0 use I=lambda. This proves the moment bounds around
(1/2)ln(2 pi lambda), hence around the mean as well.
For lambda<=1, E|I_lambda(X)|^r=O_r(sqrt(lambda)): use
ln(X!)<=X^2, the raw Poisson moments O_r(lambda), and
lambda |ln lambda|^r=O_r(sqrt(lambda)).

As lambda->infinity, the Poisson CLT and Stirling expansion show
I_lambda(X)-(1/2)ln(2 pi lambda) converges in law to G^2/2,
G~N(0,1), with moment convergence by the preceding bounds.
Thus Var I_lambda(X)->1/2. The number of bins lambda>=ln^4 n
is (1+o(1)) B by the parabolic approximation
ln lambda=(1/2)ln n+(1/2)ln(2/pi)-2(k-mu)^2/n+o(1),
mu=(n-1)/2. The transition 1<=lambda<ln^4 n has o(B) bins,
and sum_{lambda<1} sqrt(lambda)=O(sqrt(n/ln n))=o(B), by
the binomial adjacent-ratio bound at the edge of that band.
Hence Var_{P_0}(I)~B/2. The centered fourth moments sum to O(B),
and Lyapunov gives the product code CLT. Also the fixed even
centered moments of the sum satisfy ||I-E_0 I||_r=O_r(sqrt(B))
by the independent repeated-index moment expansion.

## 2. A bounded-density restriction lemma (no conditioning log loss)

Split score bins into the left and right halves of the degree range,
separated at the center. For either half, its independent product
Poisson count and score sum have joint maximal atom O(n^(-3/2)).
To prove this, the mean count is Theta(n); if count m<cn for small
fixed c the Poisson mass is exponentially small. Otherwise its mass
is O(n^-1/2). Conditional on count m, the scores are iid binomial
truncated to the half. This distribution contains, with fixed
positive mixture weight, a uniform distribution on an interval
of w=Theta(sqrt(n)) consecutive integers (central Stirling
lower bound); hence its characteristic function obeys
|phi(t)|<=exp(-c min(1,w^2 dist(t,2pi Z)^2)).
For the uniform interval component this follows from the finite
geometric sum, and mixing preserves it with another constant.
Fourier inversion then bounds the maximal atom for m such scores
by C/(w sqrt(m))+e^(-cm)=O(n^-1). Multiplying proves the joint bound.

For any variable Y depending only on one half, conditioning on A
therefore changes its law by a uniformly bounded density: the
conditional density at a given half-realization is the complementary
half's probability of the required count and score sum divided by
P_0(A). In particular E_Q |Y|^r <= C E_0 |Y|^r for nonnegative
powers. For the full code split into both halves and use Minkowski.
This gives directly

    E_Q |I-E_0 I|^2 = O(B),      ||I-E_0 I||_{L^r(Q)}=O_r(sqrt(B))

without multiplying by the conditioning rarity or losing sqrt(ln n).
We will use the same bound for code sums over smaller bin subsets,
by splitting each subset across the two halves.

## 3. The code's fluctuations come from bins remote from the center

Let C_n be the symmetric central reservoir of bins
|k-mu|<=sqrt(n) (ln n)^(1/4), and U_n its complement.
The central reservoir contains o(B) bins, mostly with lambda large.
Consequently its centered code has product variance o(B) and,
by the two-half restriction lemma, the same L2 negligibility under Q.

Conversely the central reservoir carries almost all variance of the
physical totals. Indeed its intensity n_c=sum_{C_n}lambda_k=n(1-o(1))
and relative centered-score second moment
sum_{C_n}(k-mu)^2 lambda_k~n(n-1)/4. The tail count N_u and centered
score sum S_u-mu N_u have product variances respectively o(n) and
o(n^2), by the binomial tail estimate (or its bounded standardized
fourth moment plus the tail probability). Let their expectations
be n_u and zero, the latter by symmetry. Then typically the
remaining central target count is n_c+o(sqrt(n)) and its centered
score sum is o(n).

For a deterministic central count m=n_c+o(sqrt(n)), the central
count mass is (1+o(1))/sqrt(2 pi n_c). Conditional on m, scores
are iid truncated to C_n with exact mean mu and variance
sigma_c^2~(n-1)/4. Their standardized absolute third/fourth
moments are uniformly bounded, as the truncation has probability
1-o(1). The same uniform interval mixture in Section 2 supplies
the characteristic-function envelope. The elementary triangular
local CLT therefore gives, uniformly at any target s with
s-m mu=o(n),

    Pr(sum central scores = s | m)
        = (1+o(1))/(sqrt(2 pi m) sigma_c).

For clarity, use the Fourier integral on [-pi,pi]; at
t=u/(sigma_c sqrt(m)) the centered characteristic function to
the mth power tends to exp(-u^2/2) by the third-moment expansion.
The interval-mixture bound supplies an integrable Gaussian
envelope for |t|<=1/w and an exponentially small remaining
integral. A phase shift of o(sigma_c sqrt(m)) changes the limiting
integral by o(1). All this is on the integer lattice with span one,
even when mu is a half-integer.

The central joint mass at the typical complementary target is
therefore (1+o(1)) P_0(A), by the exact denominator in Section 1.
Its maximal joint mass is O(n^-3/2) by the same argument as
Section 2. Thus the density of the tail-bin product law under Q
relative to P_0 tends to one in probability and is uniformly
bounded. In particular it converges to one in L1: the tail-bin
law is asymptotically unaffected in total variation by the two
constraints, despite their original polynomial rarity.

The product tail code has the same Gaussian limit and leading
variance B/2 as the full product code, because the omitted
central code has variance o(B). Its centered normalized fourth
moment is bounded, hence the bounded-density transfer gives
both convergence in distribution and convergence of its first
two moments under Q. Adding the central code, negligible in L2(Q),
proves

    (I-E_0 I)/sqrt(B/2) => N(0,1) under Q,
    E_Q I-E_0 I=o(sqrt(B)),  Var_Q(I)~B/2.

The distinction is that the two sums constrain the central carrier,
where a vanishing proportion of the information fluctuations live;
the remote moderate-deviation thresholds supply the variance.

## 4. Actual surprisal and residual weighting

On the common typical set of McKay--Wang, P/Q=1+o(1) and
I_P=I+ln P_0(A)-ln(P/Q). The code I and I_P are at most O(n^2)
on their respective physical supports: each possible score vector
has count n, binomial probability at least 2^(-(n-1)), and each
possible actual histogram has probability at least 2^(-n(n-1)/2).
The rare-set probability is smaller than every fixed inverse
power of n under both P and Q. Thus the typical likelihood
comparison transfers the CLT and centered second moment to P,
and the log-ratio correction has vanishing L2 on actual P.
The resulting mean centering can be replaced by the actual entropy
H(P), proving the theorem.

For a density W with E_P W=1 and bounded E_P W^2,

    H(P_W)-H(P)=E_P[(W-1)(I_P-H(P))]-D_KL(P_W||P).
    
The first term is O(sqrt(B)) by Cauchy-Schwarz and the variance
just obtained; 0<=D_KL<=ln E_P W^2=O(1) by Jensen.
In particular if W is the Hamilton residual-mass density and
its bounded second moment is established, both larger mean
entropy coefficients and the boundary term of order
sqrt(n/ln n) survive, since sqrt(B)=o(sqrt(n/ln n)).

Bounded L2 density by itself cannot improve this: take
W=1+epsilon[tanh((I_P-H(P))/sqrt(B/2))
               -E_P tanh((I_P-H(P))/sqrt(B/2))]
for small fixed epsilon>0. It is bounded positive and normalized.
Gaussian convergence plus uniform second moments gives the
covariance term asymptotic to a positive constant times sqrt(B);
its KL stays bounded. Thus further improvement for the specific
Hamilton residual weight needs distinct structural information
about covariance with the fluctuating code, not just its moments.
