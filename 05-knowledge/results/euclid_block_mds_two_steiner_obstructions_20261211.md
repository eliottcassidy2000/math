# Two Steiner systems obstruct the top block-MDS rung in characteristic two

11 December 2026. This completes the parity gap in [Euler's four-branch Steiner argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797023369991439). It is a direct proof in the additive block model of a bound also implied by [Alderson's account of the stronger Bruen–Silverman result for unrestricted MDS codes](https://www.unb.ca/faculty-staff/directory/_resources/pdf/sase/alderson/mds-codes.pdf), Theorem 1(e) in the posted version: the top length with dimension at least four and alphabet greater than two requires the alphabet size divisible by 36. No stronger general coding-theory bound is claimed here.

Let Q=q^s>=4 be a power of two. Suppose d=Q+3 subspaces V_i of dimension s in F_q^(4s) have every four in direct sum. Mod out by V_i+V_j. The other Q+1 branch images are pairwise disjoint s-spaces in a 2s-space and partition its nonzero vectors. Thus, for a vector v not in V_i+V_j, there is exactly one k outside the pair with v in V_i+V_j+V_k.

## An exterior vector produces a Steiner system on d labels

The union of the two-branch spans has size
    1 + d(Q-1) + binomial(d,2)(Q-1)^2.
Each strictly supported vector in this count is counted exactly once, by independence of any four branches. Its complement has size (Q-2)(Q-1)^2(Q+1)/2>0. For a vector in that complement, all pairs extend to unique covering triples. Every triple has full support, and uniqueness makes these triples an STS(d).

## A supported vector produces a second Steiner system on d-2 labels

Choose v=v_a+v_b with both components nonzero. For any pair i,j outside {a,b}, independence of four makes v nonzero in the quotient by V_i+V_j. The spread still supplies a unique branch k. It cannot be a or b, because the four branches a,b,i,j are in direct sum and the other prescribed nonzero component would be absent. The covering triple also has full support: otherwise v would belong to a two-branch span disjoint from a,b. Thus every pair outside {a,b} extends uniquely within that set, making an STS(d-2).

A Steiner triple system needs order 1 or 3 modulo 6 (count triples through each point and then all triples). Both conditions together force d=3 mod 6, hence Q=0 mod 6, impossible for a power of two. At Q=2 the exterior count is zero, so that exception is not excluded.

## Application to the hidden-length budget

For j>=4 omitted branches at full hidden length jsc, the residue branch images are s-spaces with every j in direct sum. Quotient by any j-4 of them and apply the four-branch result. Thus the full budget requires
    d <= Q+j-2
in even characteristic with Q>=4, regardless of whether the block maps are linear over F_Q. Above this length the residue quotient needs at most js-1 cyclic slots, so the hidden length is at most (js-1)c even with unequal Smith exponents. This is a necessary bound only; it does not assert that Q+j-2 is always attainable. The outside-versus-inside probe is the useful geometric distinction in this proof.
