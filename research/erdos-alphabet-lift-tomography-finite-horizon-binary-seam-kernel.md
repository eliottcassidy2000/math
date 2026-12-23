# Alphabet-lift tomography: finite horizon and exact invisible binary-seam fibers

**Proved.** For any sharp colored block-tree carrier on N>=2 physical words, all future aggregate alphabet-bank lift counts are determined by those with total added excess at most N-2 (using the existing Abel tomography at each order). This finite horizon does not imply reconstruction: even the full *named* slot polynomial is blind to binary-edge rewiring, and there are nonisomorphic mixed ternary/binary carriers on seven words with identical lifts at every order. With exactly one nonbinary block the aggregate invariant has an exact complete description. We also count the entire named physical binary-rewiring fiber for any fixed nonbinary block forest.

## 1. Strip a symmetric factor before interpolation

Use [the peer Abel tomography](https://github.com/eliottcassidy2000/math/commit/4bcc29d47682e73c15ce1465b829f23693d099f4) and [simultaneous lift kernel](https://github.com/eliottcassidy2000/math/commit/3b56c85db2b0849d145b310f915b4838ef2588e0). For named old word vertices v with block arities h_v (number of incident blocks), put
    K_H(a) = product_v (1+a_v)^h_v
             product_B (1+sum_{v in B}a_v)^(|B|-2).
Every aggregate lift count is determined by the moments Phi_lambda, sums of K over weak compositions a with positive-part multiset lambda. Conversely the Abel transform recovers precisely these moments at every excess r. In other words the entire lift sequence is equivalent to the symmetric polynomial average of K over all permutations of the N variables: at a nonnegative integer vector of shape lambda, its value is Phi_lambda divided by the number of such vectors. Excess zero gives K(0)=1.

Because N>=2 and every word meets a block, every h_v>=1. Divide K by the symmetric factor product_v(1+a_v), before taking its symmetric average. The reduced polynomial
    R_H(a)= product_v (1+a_v)^(h_v-1)
            product_B (1+sum_{v in B}a_v)^(|B|-2)
has total degree
    sum_v(h_v-1)+sum_B(|B|-2)=2 sum_B(|B|-1)-N=N-2,
using the block-tree equation sum_B(|B|-1)=N-1. The divisor factor is nonzero on the entire interpolation grid, and symmetric, so all its reduced symmetrized values of excess <=N-2 are known from the same Phi banks.

For any polynomial of total degree <=D, its multivariate Newton expansion in products binom(a_i,alpha_i) with sum alpha_i<=D has coefficient the corresponding forward difference at zero: only integer vectors of total sum <=D are needed. Thus the entire reduced symmetric polynomial follows from r<=N-2. Multiplying the stripped factor back, evaluating at any larger slot allocation and inverting the moment grouping predicts all future lift counts. The finite number of expensive input bank profiles is at most sum_(r=1)^(N-2) p(r), not all orders or all future alphabet types. For N=2 the reduced polynomial is the constant 1, so the statement also covers the empty bank horizon.

Two direct recoveries: on the diagonal a_v=z, K_H=(1+z)^sum h_v product_B(1+|B|z)^(|B|-2); its roots -1/b identify the number of all nonbinary b-blocks, hence the number of binary blocks from the block-tree equation. On a single-slot ray K_H(z at v)=(1+z)^deg_H(v); its symmetric average recovers the ordinary degree multiset. Neither determines adjacency in general.

## 2. Exact named kernel and binary rewiring count

Before symmetrizing, unique factorization over Q[a_1,...,a_N] recovers every h_v (single-variable factors) and every nonbinary block as its exact named vertex set (multi-variable affine linear factors, constant term 1, nonzero exponent |B|-2). Conversely these data determine the entire named K. Binary edges have exponent zero and enter only through the incident block arities. This is an exact description of the invisible *physical* edges, not a claim that the colors on different blocks are themselves recoverable.

Fix those named nonbinary blocks and h_v, and set b_v=h_v minus the number of fixed nonbinary blocks meeting v. The remaining binary graph must realize the b_v. Contract all connected components C of the fixed nonbinary block forest, including isolated vertices, to k supernodes. A binary edge cannot connect vertices in one component, and the quotient must be an ordinary tree: any quotient cycle or duplicate supernode edge would make the original block incidence graph cyclic. Conversely any tree on the components, distributing its endpoints to physical vertices according to the prescribed b_v, gives a valid connected block tree. Let d_C=sum_(v in C)b_v. For k>=2 validity requires d_C>=1, sum d_C=2(k-1), b_v>=0. The exact number of different named binary edge sets is
    (k-2)! product_C d_C / product_v b_v!.
Indeed the labeled component-tree count with these degrees is (k-2)!/product_C(d_C-1)!, and each group has d_C!/product_(v in C)b_v! allocations of its distinct incident neighbors. These choices are all independent. At k=1 only the empty binary edge set is possible. This counts named physical block carriers, ignoring the assignment of shared old colors to blocks; in particular all these graphs can be realized as sharp families with one new distinct coordinate per block, of alphabet size |B|. In that construction N and the old alphabet multiset are fixed across the fiber.

Concrete mixed example, N=7. The common triangle is {0,1,2}. The first graph has binary edges 03,34,35,46; the second has 04,43,35,36. In both, the named arity vector is (2,1,1,3,2,1,1), so the named K is identical. Yet the unique triangle attachment 0 is adjacent to a degree-three outside vertex in the first and a degree-two outside vertex in the second. The physical block graphs are nonisomorphic. Their lifted alphabet counts are identical at every excess and for every new alphabet bank; even labeled slot allocations cannot break the collision. There are exactly three named completions for this fixed arity vector (the two choices where 4 attaches another leaf of 3 are isomorphic). No smallest-collision claim is needed here.

## 3. Complete aggregate invariant when there is exactly one nonbinary block

Suppose its size is b>=3. Substitute y_v=1+a_v and let e_v=h_v-1. The reduced polynomial is
    R_H = (product_v y_v^e_v) (sum_{v in B} y_v - (b-1))^(b-2).
The symmetric average is therefore determined by exactly the unordered global multiset of exponents e_v and the unordered multiset of those exponents restricted to B (together with b, which the diagonal already recovers). Conversely the lowest nonzero homogeneous component in y is (-b+1)^(b-2) times the symmetric average of the monomial with exponent profile e. It uniquely recovers the global profile. The next component is a known nonzero constant times sum_(v in B) sym(y^(e+unit_v)). Distinct values e_v give distinct bumped profiles: remove one entry a and add one a+1, which identifies a from the resulting multiplicity change. Hence their coefficients reveal the number of vertices of each exponent within B. This proves exact necessity as well as sufficiency. For no nonbinary blocks the same monomial argument reduces the whole lift invariant to the degree multiset. For multiple nonbinary blocks the polynomial still gives an exact finite invariant and the named kernel above, but we do not claim the symmetrized invariant classifies all those mixed hyperedge patterns.

## 4. Named binary-fiber replay

Independently enumerated all graphs with one fixed triangle on vertices 0,1,2, contracting it to one component and generating every labeled tree on the remaining N-2 components through Pruefer words. Each incident edge of the triangle component was then independently assigned to one of its three physical vertices. Grouped by the named vector b and checked the exact formula for every fiber. Results:
    N | physical graphs | named K fibers | max fiber
    3 | 1     | 1   | 1
    4 | 3     | 3   | 1
    5 | 15    | 12  | 2
    6 | 108   | 46  | 6
    7 | 1029  | 175 | 18
    8 | 12288 | 666 | 72
All 13,444 graphs checked; totals for N>=4 also obey 3*N^(N-4), by weighting the contracted triangle vertex by 3 in the ordinary tree degree enumerator. The factorization theorem proves all-order equality, independently of a finite lift-count test.

## 5. Archive roads and actual scope

- [July THM-2924 Macaulay–Newton atlas](https://github.com/eliottcassidy2000/math/blob/77f6dff43fa1ca0f4401768236e3bbf56cf33226/01-canon/theorems/THM-2924-diameter-six-macaulay-newton-atlas.md): denominator clearing and certified polynomial degree turn an infinite depth question into finite Newton checks. Here stripping the common symmetric vertex factor reduces the needed excess from 2N-2 to N-2 exactly.
- [THM-3438 weighted lift degree spectrum checker](https://github.com/eliottcassidy2000/math/blob/77f6dff43fa1ca0f4401768236e3bbf56cf33226/04-computation/jc_weighted_lift_degree_spectrum_thm3438.py): sparse exact polynomial cancellations leave a generic reconstruction but also a collision. Here complete named factorization explicitly identifies the invisible binary seam, with a closed Pruefer fiber count in place of an inverse polynomial's sheets.
- [November S188 named module reversal and TT3 degree tomography](https://github.com/eliottcassidy2000/math/blob/77f6dff43fa1ca0f4401768236e3bbf56cf33226/00-navigation/S188.md): exact named response invariants can separate a cyclic quotient while equal-profile children still require mixed directions. Here even all aggregate lift moments can lose old physical adjacency; the label-preserving kernel shows precisely which binary edges disappear. The observed and hidden quantities are different from tournament Hamiltonian responses.
- The live Abel transform supplies invertibility at each excess; this note closes the needed horizon and shows a mixed-carrier obstruction. It is a restricted sharp forest lift theorem, not a general tournament-isomorphism algorithm, #151 solution, or absolute-shtuka reconstruction.
