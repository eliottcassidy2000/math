# Two opposed high moves give a uniform +2 tournament repair

This returns to the [physical weighted Heisenberg word](../chanpak_heisenberg_target_20261115/GAP_HEISENBERG.md), [MRB absolute tail obstruction](../chanpak_collatz_mrb_fibers_20261116/MRB_PRESSURE.md), [mod-247 opposed rotations](../factorization_9_4_hexagon_19_20261208/README.md), and [the 27 divisor-budget trade](../pentagon_jacobian_collatz27_divisor_exchange_20261208/README.md). The exact heights of a family are not inferred from modular or signed coverage.

## 1. A single small exchange cannot remain small

Use a transitive spine with one apex, A meaning the apex beats the spine vertex, and B meaning the reverse. A word beginning A and ending B gives a strong tournament. Write a_u(t)=Σ_(A positions i) t^(|u|−1−i), b_u(t)=Σ_(B positions i) t^i, and C_w(t)=Σ_(i<j, A at i, B at j) t^(j−i−1) with 0^0=1. The earlier odd-cycle expansion gives
    H(w)=1+C_w(2)+C_w(0),
    Q(w)=2^(n+1)+2^(n−1)[C_w(3/2)+C_w(1/2)],
for the ordinary Hamiltonian count and the two-slot cover count (empty slots permitted), with n spine vertices.

For a single BA→AB in u BA v, direct counting gives
    ΔC(t)=1+(t−1)(a_u(t)+b_v(t)).
The 1 comes from the newly crossed pair. Earlier A's and later B's see the other endpoint shifted one place. In particular ΔH≥2 and the exact half-step is
    1+[a_u(2)−a_u(0)+b_v(2)−b_v(0)]/2.
At t=1 this is the older unit area move, but it does not remain unit in H. In a strong word, prefix length L and suffix length R must be positive, and their outermost A,B contribute at least f(L), f(R) respectively, where f(1)=0 and f(s)=2^(s−2) for s≥2. Hence the least half-step at fixed length n≥4 is exactly
    1+f(floor((n−2)/2))+f(ceil((n−2)/2)).
Balance minimizes the convex sum. A prefix AB^(L−1) and suffix A^(R−1)B attain it. Thus the elementary swap makes +2 only at n=4 and its smallest possible effect thereafter grows exponentially.

## 2. Two opposed high moves cancel physically

Use two switch slots with a middle word v of length k. Compare w_+=u AB v BA w and w_−=u BA v AB w. There is an exact identity
    C_(w_+)(t)−C_(w_−)(t)
      =(t−1)[(1−t^(k+2))(a_u(t)−b_w(t))+(b_v(t)−a_v(t))].
Both end coordinates of the cross-pair distance move together between these two words, so that cross term cancels. Contributions to the two gaps from the exterior have opposite weights; the only remaining imbalance is in the middle. This can also be checked by the Heisenberg concatenation law.

Now take any nonempty u starting in A, and take w to be its reverse with A and B exchanged. Then a_u=b_w as polynomials. With v=BB, b_v−a_v=1+t so
    ΔC=t²−1,    ΔH=2.
**Both are actual strong tournaments**, at arbitrary even spine length ≥8. Either individual switch can be large; the pair cancels. Moreover a_(w_+)+b_(w_+)=a_(w_−)+b_(w_−) as polynomials: the two changes in a and b are negatives because |u|=|w|. This is a preserved symmetric boundary reading, not preservation of each named port. The exact side slopes are allowed to move together, in line with the user's earlier requested strategy.

## 3. A sharp boundary, and a way to try to pass it

For every such mirror-matched exterior, put D_v=b_v−a_v. Its coefficients lie in {−1,0,1} and are palindromic in the formal length k. The condition ΔH=D_v(2)−D_v(0)=2 forces either D_v=t or
    D_v=1−t−...−t^(d−1)+t^d, d≥1.
Indeed the highest nonzero coefficient must be +1 and its smallest possible net after powers 2^1 to 2^(d−1) is exactly 2, attained only when all those coefficients are −1. Palindromicity forces an equal constant +1 unless d=1 with the sole nonzero coefficient in the middle. Thus the list is exhaustive. All displayed forms are physically obtainable: use opposite letters in zero-coefficient reflected pairs; use BB for coefficient +1 and AA for −1.

Then ΔQ=2^(n−2)[D_v(3/2)−D_v(1/2)]. The bracket equals 1 for D_v=t and 4−(3^d+3)/2^d for the other forms. It is never zero (reduce the proposed equality 3^d+3=2^(d+2) mod 3). So the clean **two-switch mirrored +2 cannot simultaneously freeze Q**. This is an obstruction to this exact design, not to changing the host or adding another contact.

There is a concrete next direction: d=2 and d=4 have opposite Q signs and scaled increments in ratio 1:−5 when the mirror exterior length is the same. For d=2 the integral factor 2^(d+2)−3^d−3 is 4; for d=4 it is −20, with common multiplier 2^(2|u|+3). In an additive combination, five short repairs and one long repair would cancel Q while adding 12 to H. Physical joint additivity is unproved: a larger tournament can introduce mixed terms. The next test is to place those six seams so each crossing response is read once, not to assume that independent scalar increments add.

The linked atlas gives a general capacity/projection criterion to formulate that test and connects much older independent work.
