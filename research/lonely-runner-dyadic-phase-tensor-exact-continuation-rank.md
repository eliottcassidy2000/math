# Dyadic phase tensors: full continuation rank at degree two, a first fourth-order loss

Use the physical odd-numerator grid t=r/N²+k/N for N=2^h≥16. As in the [quarter-band proof](https://github.com/eliottcassidy2000/math/blob/4f237296aa8d0095a8079ce5e65b8394fca321ce/research/lonely-runner-dyadic-quarter-band-rigidity.md), a guard 4u is safe for every shift k at phase r precisely when ur lies in the middle half modulo N. Phase and guard class lie in G=(Z/N)^×/{±1}, with n=N/4, involution c. Let A_u(r) be the safe indicator; f_u=2A_u−1 is its sign.

## Two ranks that answer different questions

For an arbitrary phase state w∈Q^G the continuation tensor evaluates
   
    E_w(u_1,...,u_j)=Σ_r w(r)∏_i A_{u_i}(r).
   
It is the diagonal contraction of j copies of the arithmetic table A_u(r). Over Q the degree-at-most-one flattening (columns the empty continuation and the one-guard continuations) has rank n/2+1. The signs span the n/2-dimensional odd sector by the primitive-character argument in the quarter-band proof; the constant is independent.

But the degree-at-most-two flattening has **full rank n**. Multiplication by f_1 identifies the odd and even sectors, since f_1(cr)=−f_1(r) and f_1²=1. The functions f_1 f_u are degree-at-most-two polynomials in the safe indicators, and together span the even sector. Therefore any rational linear state compression that suffices for exact continuation counts through two additional guards must retain n dimensions. Given the full table there are even enough tests with just a single fixed pivot guard in the two-guard continuations. This is a linear lower bound for arbitrary states, not a bit bound for a restricted family of reachable states.

Even for mere nonemptiness under unrestricted continuations, different residual phase subsets are distinguishable. To isolate r, append all the guard classes that are safe at r: every phase accepts exactly n/2 classes, and no two distinct phase rows are equal since the quarter-band stabilizer in G is trivial. Thus the intersection of these tests is {r}. A symmetric-difference element distinguishes any two subsets.

## Why this does not make low-order marginals of a fixed bank sufficient

With the uniform phase state, the singleton and pair overlap counts determine all triple overlaps by antipodal symmetry. For four guards, expanding the product of (1+f_u)/2 leaves a fourth-order moment in addition to the constant and the six pair moments. This extra moment is necessary, even to decide existence, in actual multiplication tables.

At N=64 consider the two ordered lists of odd parts (1,3,7,9) and (1,3,7,17). For each list the singleton counts on G are (8,8,8,8), the labeled pair counts in order 12,13,14,23,24,34 are (3,4,4,3,3,4), and the labeled triple counts in order 123,124,134,234 are (1,1,2,1). Yet the first list admits r=31 (and its sign mate modulo 64), and the second has no common phase. The valuation-two speeds themselves are (4,12,28,36) and (4,12,28,68). Checked directly on the sixteen odd representatives below 32. At N=16 and N=32, an exhaustive count over all ordered banks up to scaling the first guard to 1 (with repeats allowed) finds no such disagreement in four-way nonemptiness with identical labeled pair counts.

## What Kleene gives, and what makes the certificate finite

[Kleene's recursion theorem](https://doi.org/10.2307/2267778) makes an effective program transformation that receives its own index possible at a fixed point in computed behavior. Here one can apply it to a program compiler: given e, produce a program on (w,L) which sums w when the finite guard list L is empty, and otherwise calls program e on (w A_u, tail(L)), where u is the head. The fixed-point program has the exact tensor semantics because an independent induction on |L| proves totality and verifies every call. The certificate is the chain of integer mask intersections (or diagonal rational contractions), and its checkable decrease is the length of the remaining list. A self-reference alone would not prove totality, certify lonely times off the finite grid, or discharge the unbounded runner conjecture. A compression using only the already named pair/triple counts cannot replace this state, as the two four-guard lists show.

    from itertools import product
    for N in (16,32,64):
        U = tuple(range(1,N//2,2))
        row = {u:{r for r in U if N//4 < (u*r)%N < 3*N//4} for u in U}
        def reads(z):
            s = [row[u] for u in z]
            return tuple(len(s[i]&s[j]) for i in range(4)
                         for j in range(i+1,4)), set.intersection(*s)
        if N < 64:
            seen = {}
            for tail in product(U, repeat=3):
                key,out = reads((1,)+tail)
                assert seen.setdefault(key,bool(out)) == bool(out)
        else:
            a, yes = reads((1,3,7,9))
            b, no = reads((1,3,7,17))
            assert a == b == (3,4,4,3,3,4) and yes == {31} and not no

This is about the intersection of full-shift-safe phases for specified guards. Empty intersection need not mean there is no lonely shift or lonely time.
