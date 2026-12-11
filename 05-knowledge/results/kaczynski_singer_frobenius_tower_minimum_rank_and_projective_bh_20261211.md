# Minimum rank for a full Frobenius tower and a projective B_h construction

2026-12-11. The [fixed-hyperplane census](kaczynski_singer_frobenius_fixed_hyperplanes_and_cubic_stride_20261211.md) decides when a single invariant codimension-one chart is possible; it does not minimize the dimension or decide what happens if no invariant hyperplane exists. Here is an exact minimum in an infinite field-size regime.

Let p be prime, m>=3, q=p^k with gcd(k,m)=1. Write m=p^a n with p not dividing n. For divisors s>1 of n let f(s)=ord_s(p). Then the minimum F_q-linear rank containing 1 and the entire absolute Frobenius orbit of a full-degree element of F_(q^m), for all sufficiently large such q, is

    R = 1 + (p^(a-1) if a>0, else 0)
          + min { sum_(s in S) f(s) : S subset of divisors s>1 of n,
                                      lcm(S)=n }.                    (1)

The empty lcm is 1. The same minimum holds if the element is required to be a projective generator or a fixed dilation of one. Equivalently this minimizes the rank of a Frobenius-stable F_q-subspace containing 1 and such an element. At every q with gcd(k,m)=1, (1) is a lower bound. The argument in fact gives (1) for a full-degree element at every such q, even before the primitive sieve: each minimum-rank module has an F_p-cyclic generator in its descended subspace, which has exact Frobenius period m and stays full degree over F_q.

## Proof

Write F for absolute Frobenius. If W is stable under F, it is stable under F^m: the latter is a generator of Gal(F_(q^m)/F_(p^m)) and restricts to a generator of Gal(F_q/F_p), since gcd(k,m)=1. Galois descent gives

    W = F_q tensor_(F_p) W_0,  W_0 = W intersection F_(p^m).

The ambient tensor product is the field because of coprime degrees. On W_0 the operator F is linear over F_p. By a normal basis the ambient module is the cyclic module F_p[X]/(X^m-1). Its invariant subspaces are exactly the cyclic modules specified by their monic annihilator A dividing X^m-1; their dimension is deg A. The fixed line F_p lies in W_0 exactly when X-1 divides A. On W the q-Frobenius is linearly extended from F^k on W_0, which has the same order as F on W_0. A full-degree point in W requires that order to be m. Conversely if the order is m, a cyclic vector of W_0 has F^k-period m and therefore full field degree over F_q.

Since X^m-1=(X^n-1)^(p^a), all irreducible factors from a given cyclotomic index s|n have degree f(s) and root order s. A factor with multiplicity j contributes order s times the least p-power >=j. The common tame order is the lcm of the represented s. It costs at least f(s) to represent each s>1; one factor of that order suffices. The compulsory factor X-1 costs one. If a>0 at least one multiplicity must be >=p^(a-1)+1, incurring at least p^(a-1) additional degree. Spending all that extra degree on X-1 attains the lower bound. This proves (1); the minimization is a weighted divisor cover, or an elementary lcm-state dynamic program.

For a minimum W choose a full-degree cyclic vector theta as above. The affine line theta+F_q stays in W. Katz's [line character-sum bound](https://web.math.princeton.edu/~nmk/old/estcharsums.pdf), applied as in the fixed-hyperplane census, gives a projective generator or a specified hth power of one there for all sufficiently large q, h fixed. The exact span of 1 and its full orbit cannot be smaller than R, so any such point attains the rank.

For example, in characteristic 2 the minimum ranks for m=3,4,6,7,8 are 3,3,4,4,5. In extension degree 21 over characteristic 2 the one-factor option costs ord_21(2)=6, whereas the pair of orders 3 and 7 costs 2+3=5; with the scalar this gives rank 6. For m=p^a the answer is exactly 1+p^(a-1). If m is prime distinct from p, it is 1+ord_m(p). This removes the special power-coordinate condition in the universal digit test, without contradicting that test.

## Projective B_(m-1) sets in the two-dimensional regime

The minimum rank is 2 exactly when m|p-1 or m=p. In the tame case the nonconstant direction is an eigenline; in the wild case it comes from a length-two unipotent block. For every sufficiently large eligible q take W=span(1,u) with u a fixed hth power of a Singer generator G. Then the q+1 logs of the projective points in W form a B_(m-1) set in the cyclic group of order N=(q^m-1)/(q-1), and hence also for their integer representatives in [0,N-1]. Here B_j means that equal j-term sums, with repetition permitted, have identical multisets.

Indeed each projective point is represented uniquely by 1 or by u+c with c in F_q. Equality of two j-term sums of logs makes the two products equal up to a nonzero scalar. They are evaluations of monic products in X of degree <=j, with the factors 1 interpreted as unused degree. If j<m, the equality at u forces equality as polynomials up to that scalar, hence the scalar is 1. Unique factorization recovers the finite factors, and j recovers how many 1s there were. In particular this includes the whole tower 0,h,hp,hp^2,... modulo N. For any fixed finite initial segment the marks are eventually ordinary integers in [0,N-1]. The size has the optimal exponent 1/(m-1) in N. This is one order lower than the degree-m affine Bose construction, but also works in the wild case m=p, which arises from projective rather than affine invariance. It is not a claim about arbitrary four-mark seeds or the Artin tail.

## Replay and archive connections

At q=p, enumerated every full-degree point for p in {2,3,5,7}, m>=3,
p^m<=18000. Used a primitive-polynomial exponent table, formed each absolute Frobenius orbit, and row-reduced its coordinate vectors together with 1. All 24 field minima and 80,976 full-degree points were checked against the minimum from the divisor dynamic program (the minima agreed; individual ranks may be higher).

Three sampled prompts: [full nontriangular matrix interpolation](https://github.com/eliottcassidy2000/math/blob/b30e8c5781d1580b776a4bf2d96131b83d55d6c9/05-knowledge/results/absolute_shtuka_full_nontriangular_matrix_chart_20261210.md)
suggested optimizing rank before counting choices of basis;
[the marked Artin torsor sector](https://github.com/eliottcassidy2000/math/blob/901a40b12ca91ef3af7ea9fbe20816ec716f2806/05-knowledge/results/gestalten_absolute_artin_shtuka_first_sector_20261208.md)
suggested descending with the scalar mark still attached;
[the tournament vortex/Pfaffian floor](https://github.com/eliottcassidy2000/math/blob/c21c071839cef3e35f30e3465d50ece54f3fa691/01-canon/theorems/THM-466-tournament-determinant-hadamard.md)
suggested locating the smallest primary witnesses to an otherwise global condition. Here those are the prime-power tame-order requirements in the lcm, plus a separate wild multiplicity floor.
