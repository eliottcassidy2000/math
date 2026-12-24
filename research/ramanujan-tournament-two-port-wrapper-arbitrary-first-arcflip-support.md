# A guarded two-port wrapper gives arbitrary first support of a single score-neutral arc flip

2026-12-24. Answers the open construction question of the [exact port derivative and delayed-support examples through order nine](https://github.com/eliottcassidy2000/each-problem/commit/00ad2be702a9f9deddc747cba7487b5519cc986a). For every integer k>=5 there exist two strongly connected tournaments of the same finite order differing by a single score-neutral arc reversal, with identical aggregate Hamilton path counts on every induced support size less than k and different counts at k. The order grows exponentially in k in this construction; we do NOT assert that first difference can always wait until the full order.

## 1. Retain a weighted cycle register

In the squarefree commutative ring on variables x_i (x_i²=0), put

    L_T=sum_i x_i + 2 sum_{named directed odd cycles of length>=3} product_{i in C}x_i.

Set P_T(z;t) to the aggregate univariate specialization of exp(t L_T) AFTER the squarefree arithmetic is completed: for each monomial x_U replace by z^|U| and sum. It counts disjoint cycle-and-singleton packs of a chosen support, weighting each odd cycle by 2t and each singleton by t. At t=1 the Rédei–Berge identity ([Grinberg–Stanley](https://arxiv.org/abs/2307.05569), as used by the cited derivative) gives precisely the aggregate induced Hamilton polynomial. Every support in L_T is odd, hence L_T(-x)=-L_T(x). In particular the odd-support part of exp(L_T) is (exp(L_T)-exp(-L_T))/2.

## 2. The literal wrapper

Take equal-order tournaments A,B on disjoint cores. Add singleton ports u,v. Orient

    u -> A -> v -> B -> u,     A -> B,     u -> v.

Let T be this board and T' be obtained solely by reversing u->v. Both boards are strong, since the four modules form a directed cycle; arcs within each core are arbitrary. The port scores before the flip are |A|+1 and |B|, so the score multiset is unchanged.

Delete the port arc temporarily. Every simple u-to-v path has all internal vertices in A: it must start in A and cannot leave into B and still reach v without revisiting u. Likewise every simple v-to-u path uses only B. A path closes to a directed odd cycle exactly when its inner support has odd cardinality.

The residual cores not used by the changed cycle are an ordinal sum, so their cycle-and-singleton pack polynomials multiply. By the named port derivative, every changed disjoint pack contains exactly one added or removed odd cycle through u,v. Its weight is 2t times the residual pack weight. The internal path count on S is H(A[S]), which is the coefficient of x_S in exp(L_A), not in exp(t L_A).

To sum over all odd S in A, remember disjoint physical supports during multiplication: the product of its odd-part exp(L_A) with exp(t L_A) is

    (exp((t+1)L_A)-exp((t-1)L_A))/2.

After aggregate specialization, the exact identity becomes

    P_{T'}(z;t)-P_T(z;t)
       = t z² { [P_A(z;t+1)-P_A(z;t-1)] P_B(z;t)
                 -[P_B(z;t+1)-P_B(z;t-1)] P_A(z;t) }.

There is no assumption that general Hamilton paths in a blown-up tournament keep modules contiguous. The only paths claimed contiguous are the actual simple port paths in the arc-deleted four-module arrangement, proved above.

## 3. Arbitrary delay by recurrence

Suppose P_A-P_B has its first nonzero coefficient at support k, as a polynomial in t, with coefficient delta(t). As P_A(0;t)=P_B(0;t)=1, the above identity shows that all lower coefficients of the wrapper difference through k+1 vanish identically, and the coefficient at k+2 is

    delta_new(t)=t [delta(t+1)-delta(t-1)].

For any nonconstant delta this is nonzero and has the same degree, with leading coefficient multiplied by twice that degree. In particular both a nonzero linear multiple of t and a nonzero quadratic multiple of t² propagate unchanged in form, with scalar factors 2 and 4, respectively.

Odd support: start with A a directed triangle and B a transitive triple. Their first weighted difference is 2t at support3. Wrap, then take the two resulting boards as the new equal-order cores. Induction gives delay k=3+2r, leading coefficient 2^(r+1)t, at order n=5*2^r-2 for every r>=1. The final difference at t=1 is never zero and every flip is score-neutral by construction.

Even support: use the [explicit six-vertex witness](https://github.com/eliottcassidy2000/each-problem/commit/00ad2be702a9f9deddc747cba7487b5519cc986a) mask84, flip 1->3. Its unweighted proper aggregate ties force equality of the counts of triangles and directed five-cycles, the only nonsingleton pack types on supports up to 5. At support6 the only additional type is two disjoint triangles, with delta -4t² (23 paths become 19). Thus the weighted difference is exactly first at support6 for all t. Iteration gives k=6+2r, coefficient -4^(r+1)t², and order n=8*2^r-2 for r>=0. For r=0 it is the original witness; every r>=1 wrapper is strong and neutral. The original order6 witness itself is strong as well (direct check), and if strongity of r=0 were not required, r>=1 would still give all sufficiently large even delays.

This proves arbitrary prescribed first support k>=5. Ordinal singleton padding can preserve a threshold at still larger orders if strongity is no longer required. The result does not answer whether one can arrange n=k for all k.

## 4. Independent literal path replay

Construct the wrapper as stated, count distinct-vertex paths by subset/endpoint DP truncated at the claimed support. Direct checks for odd chain r=1 and r=2 and even chain r=1:
    
    order 8, support 5: aggregate difference [0,0,0,0,0,4]
    order 18, support 7: [0,0,0,0,0,0,0,8]
    order 14, support 8: [0,0,0,0,0,0,0,0,-16].

The weighted induction handles all later stages without enumerating larger boards.

Archive lenses: [the arc-flip score law](https://github.com/eliottcassidy2000/math/blob/8c661deedbb0fe8fa7f085279f3beffc12ba05ca/01-canon/theorems/THM-121-arcflip-path-count.md), [finite Fredholm log](https://github.com/eliottcassidy2000/math/commit/58ef3967b451589ea4ab9e1d5140b5dbc6099114), [squarefree tanh bridge](https://github.com/eliottcassidy2000/each-problem/commit/bc3d3b1ed8963f8dbe3761881ac195ac8026d4a8), [marked odd-cycle extremum](https://github.com/eliottcassidy2000/math/commit/3a45bfc3c041fafcdb270bdc8c2b2241bc5602b9). The extra fugacity keeps the number of occupied cycle-and-singleton pieces until the two-port operator is applied; the ordinary t=1 aggregate alone is not closed under this recursion. No Chan-Pak, boundary rank, or ordinary Collatz assertion.
