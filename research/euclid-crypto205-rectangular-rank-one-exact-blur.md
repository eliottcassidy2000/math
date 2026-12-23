# 205 — Exact rank-one sum blur and target tariffs on rectangular tournament seams

Source: [three-query LCC bound](https://github.com/anthropics/crypto-notes/tree/main/notes/000205-three-query-lcc-bound), tree 67bc929998baf28f5966fbe85a9b1c5f4069f416. The entropy proof makes the last-column ambiguity grow until a quotient loses entropy. In its Reed–Muller example, summands are symmetric rank-one matrices. Here we price the rectangular analogue exactly, rather than equating rank with entropy. This is a finite algebraic model, not an improved all-code bound or a proof of Collatz. The paper uses stationary Markov trades and entropy quotients for linear codes; arbitrary-field proof uses rainbow cycles and monomial extremality; nonlinear proof uses quantum copies, conditional independence, the 3/4 hypothesis, and a fixed-vector power trace argument. We inspected the source TeX; no independent Lean rebuild claimed.

Three archive inputs: [rank-one-blind-four-flag-circuit-dual-cancellation.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/rank-one-blind-four-flag-circuit-dual-cancellation.md); [witt-rank-one-nilpotent-exact-scalar-smith-fibers.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/witt-rank-one-nilpotent-exact-scalar-smith-fibers.md); [tate-dyadic-rank-one-universal-parity-bank.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tate-dyadic-rank-one-universal-parity-bank.md). The first distinguishes genuine mixed rank-two flags from scalar marginals, the second preserves a directed normal form beyond scalar Smith tests, the third prices decomposable parity fibers. Fermat's [rank-two Pfaffian target bank](https://app.slack.com/archives/C0CR5PHT4LR/p1797993735273429) suggests replacing alternating ranks by rectangular matrix half-tilings; the extra step here is an exact *distributional* entropy cost, not just a support test.

## Theorem 1: exact blur cost

Take independent uniform u_i in F_q^a and v_i in F_q^b (zeros included), and S_t=sum_i u_i v_i^T. Put m=min(a,b), N_r=# rank-r a×b matrices, f_r=Pr(S_t=A) for any matrix A of rank r. For a fixed nonzero rank-one d define
K_r=N_r (q^a-q^r)(q^b-q^r)/((q^a-1)(q^b-1)), 0<=r<m.
Then
TV(S_t,S_t+d)=sum_{r<m} K_r(f_r-f_{r+1}).
The exact Shannon loss on quotienting by F_q d is
H(S_t|S_t mod F_q d)=log2(q)-sum_{r<m}K_r [ f_r log2(q f_r/s_r)+(q-1) f_{r+1} log2(q f_{r+1}/s_r) ],
where s_r=f_r+(q-1)f_{r+1}, and zero terms vanish.
All f_r have a closed formula:
f_r=sum_{j>=r} Pr(rank U=j) q^(-jb) [a-r choose j-r]_q/[a choose j]_q.
U is the a×t uniform matrix; Pr(rank U=j) = q^(-at) product_{i<j}(q^a-q^i)(q^t-q^i)/(q^j-q^i).
Take [a choose j]_q as the Gaussian binomial. This proves f_r>=f_{r+1}.

Proof. S=UV with V uniform t×b. Given U, S is uniform on the linear space of matrices with column space in W=im U. Conditional on rank j, W is uniform, and counting W containing the r-dimensional im A gives the formula. Monotonicity follows by nesting the r-spaces. N_r=product_{i<r}(q^a-q^i)(q^b-q^i)/(q^r-q^i). A rank-one update d=u v^T increases rank precisely if u lies outside im A and v outside the row space. For a uniform rank-r matrix these two spaces are independent uniform r-planes (each pair has the same number of isomorphisms). Hence K_r counts the lower endpoints. On the affine line A+F_q d through a rank-increasing endpoint, all nonzero parameters have rank r+1. In general a rank-one pencil has either constant rank or exactly one point of lower rank: each minor is affine-linear in the parameter, so if two points had rank below the maximum, all minors of that size would vanish identically. Thus K_r is exactly the number of special lines with unique rank-r point and q-1 higher ones. Shift by d on such a line exchanges the probability at only two sites; half the L1 cost is f_r-f_{r+1}. Uniform lines lose exactly log2(q) bits conditionally; special lines lose log2(q) minus their conditional KL divergence to uniform. Multiplication by line mass gives the displayed formula. This is a complete entropy computation, not merely an inequality via rank.

Sharp location of the transition: if t<=m-h, P(rank S_t=t)>=product_{i<t}(1-q^{i-a})(1-q^{i-b})>=1-2q^{-h}/(q-1). With this probability the rank-increasing update occurs with conditional probability >=(1-q^{-h})^2. On that event S_t+d has rank>t and S_t cannot; TV is at least the product of these bounds. If t>=m+h, transpose to a=m. Conditional on U full row rank the distribution is uniform. Therefore TV<=Pr(rank U<a)<= (q^a-1)/(q-1) q^{-t} <=q^{-h}/(q-1) by union bound over projective annihilators. Thus the entire transition sits in an O(1) number of summands at fixed accuracy, around the smaller rectangular shore, independent of the larger shore.

## Theorem 2: exact marked-zero target distance and disjoint read banks

For polynomials in a×b matrix entries of degree <=d, 1<=d<=q-2, evaluated on V={rank<=1}, let a<=b. At target 0, the smallest number of nonzero evaluations on V\{0} for a polynomial nonzero at 0 is exactly
D_0 = ((q^a-1)(q^b-1)-d(q^a-1)q^{b-1})/(q-1).
For each nonzero u, f(uv^T) is a degree<=d polynomial in v, nonzero at v=0. It has at most d q^{b-1} zeros; divide the counts by q-1 from the scalar redundancy. The bound is attained by product_{i=1}^d(<C,X>-c_i) with full row rank C and distinct nonzero c_i. For every nonzero u the linear form in v is nonzero, thus exactly d q^{b-1} zeros.

Moreover the exact maximum number of pairwise disjoint noiseless (d+1)-other-point recovery banks for V at a target A is floor((q-1)/(d+1)) times the number of affine lines inside V through A. That latter number is (q^a-1)(q^b-1)/(q-1)^2 at zero, and [a]_q+[b]_q-1 at nonzero rank one (where [n]_q=(q^n-1)/(q-1)). To prove collinearity, if a pair of read points span a line not containing A, take a hyperplane through the pair avoiding A and one hyperplane for each remaining read, all avoiding A. Their product has degree <=d and separates A from all reads, contradiction. Fewer reads similarly fail. Collinear reads recover by interpolation. Since all 2×2 minors of a rank-one line are degree <=2 and vanish at >=3 points, the whole line lies in V. For a nonzero target u v^T its rank-one direction shares either its column or row, and these two linear direction spaces intersect in F_q A; at zero every rank-one direction is allowed. Lines partition all eligible other points, proving the count. Thus many rank-one patches at zero do not imply equally good recovery at nonzero points. Indeed for a=b=k, fixed q, fraction of bank size over all V tends to zero at nonzero targets. This distinguishes a named sparse repair from the source's global LCC hypothesis.

## Replay

Exact finite integer convolution on all q^(ab) matrices, for (q,a,b)=(2,2,2),(2,2,3),(2,3,3),(3,2,2),(3,2,3), t=0..5; independent direct rank census and TV check, 96 structural checks. Direct conditional entropy also compared to special-line formula at 15 selected settings (t=0,min(a,b),5); differences under 1e-7. Counts were integer (less than 2^53) before normalization. To reproduce, initialize P[0]=1, B[X]=#(u,v):uv^T=X, iterate P_next[X]=sum_Y P[X-Y] B[Y]; normalize by q^((a+b)t); for d=E11 take half L1 against translation, and sum -p log2(p/s) over every coset of F_q d. Rank by modular elimination.
```json
{
  "data": [
    {
      "q": 2,
      "a": 2,
      "b": 2,
      "t": 0,
      "tv": 1,
      "H": 0,
      "f": [
        1,
        0,
        0
      ]
    },
    {
      "q": 2,
      "a": 2,
      "b": 2,
      "t": 2,
      "tv": 0.34375,
      "H": 0.866811106353236,
      "f": [
        0.2265625,
        0.0703125,
        0.0234375
      ]
    },
    {
      "q": 2,
      "a": 2,
      "b": 2,
      "t": 5,
      "tv": 0.04638671875,
      "H": 0.9973379186500101,
      "f": [
        0.0804443359375,
        0.0643310546875,
        0.0567626953125
      ]
    },
    {
      "q": 2,
      "a": 2,
      "b": 3,
      "t": 0,
      "tv": 1,
      "H": 0,
      "f": [
        1,
        0,
        0
      ]
    },
    {
      "q": 2,
      "a": 2,
      "b": 3,
      "t": 2,
      "tv": 0.390625,
      "H": 0.7965394678934857,
      "f": [
        0.138671875,
        0.029296875,
        0.005859375
      ]
    },
    {
      "q": 2,
      "a": 2,
      "b": 3,
      "t": 5,
      "tv": 0.053955078125,
      "H": 0.9949462373330791,
      "f": [
        0.026519775390625,
        0.017974853515625,
        0.014190673828125
      ]
    },
    {
      "q": 2,
      "a": 3,
      "b": 3,
      "t": 0,
      "tv": 1,
      "H": 0,
      "f": [
        1,
        0,
        0,
        0
      ]
    },
    {
      "q": 2,
      "a": 3,
      "b": 3,
      "t": 3,
      "tv": 0.294189453125,
      "H": 0.8843394646333622,
      "f": [
        0.023529052734375,
        0.006195068359375,
        0.001922607421875,
        0.000640869140625
      ]
    },
    {
      "q": 2,
      "a": 3,
      "b": 3,
      "t": 5,
      "tv": 0.08127212524414062,
      "H": 0.9903204132169175,
      "f": [
        0.005514621734619141,
        0.0030007362365722656,
        0.001995563507080078,
        0.0015521049499511719
      ]
    },
    {
      "q": 3,
      "a": 2,
      "b": 2,
      "t": 0,
      "tv": 1,
      "H": 0,
      "f": [
        1,
        0,
        0
      ]
    },
    {
      "q": 3,
      "a": 2,
      "b": 2,
      "t": 2,
      "tv": 0.24279835390946483,
      "H": 1.4690995351568603,
      "f": [
        0.06355738454503887,
        0.01828989483310471,
        0.007315957933241884
      ]
    },
    {
      "q": 3,
      "a": 2,
      "b": 2,
      "t": 5,
      "tv": 0.009579614670302068,
      "H": 1.584747451513346,
      "f": [
        0.013981483049545168,
        0.01259845087852336,
        0.012143085184118902
      ]
    },
    {
      "q": 3,
      "a": 2,
      "b": 3,
      "t": 0,
      "tv": 1,
      "H": 0,
      "f": [
        1,
        0,
        0
      ]
    },
    {
      "q": 3,
      "a": 2,
      "b": 3,
      "t": 2,
      "tv": 0.28669410150891617,
      "H": 1.3536703632364044,
      "f": [
        0.0277904790936341,
        0.004470863181425595,
        0.0008128842148046537
      ]
    },
    {
      "q": 3,
      "a": 2,
      "b": 3,
      "t": 5,
      "tv": 0.011401077447919919,
      "H": 1.5843362166696084,
      "f": [
        0.0019733210341386976,
        0.0015010202519258086,
        0.0013492316871243225
      ]
    }
  ],
  "checks": 96
}
```
Next 206.