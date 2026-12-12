# The zero forest fixes the first binary digit, but leaves every admissible second digit

2026-12-12. Extends [Cauchy's zero-forest rank dictionary](https://github.com/eliottcassidy2000/math/commit/a87189fe71dfd237e73dbfd2bf3ee1793581359e). Fix an even-order forest F in which every vertex has odd degree. Consider **all** integral balanced skew fields A vanishing precisely on F and having ±1 elsewhere. Write c for the number of tree components and U for the kernel of A modulo 2. Put
```
 β_A(x,y) = (xᵀ A y)/2 mod 2,   x,y ∈ U,
```
using arbitrary integral lifts. Then **every alternating form on U whose radical contains the all-ones vector occurs**, for every such fixed F. In particular, with h=c+(c mod 2), the number of nonzero Smith entries of exact 2-adic valuation one takes every even value from 0 to h−2; the count of odd entries remains n−h. This is a mod-4 statement, not a bound on the real operator norm or the higher Smith digits.

## Mod-2 chart and the next digit

Each tree has even order and its two bipartition classes have odd size: summing odd degrees over either class gives the odd number of edges. Modulo 2 the skew field is J+L_F, with J all ones and L_F the forest Laplacian. The nullspace of L_F consists of component constants: use the incidence factorization, since a tree's edge-incidence columns are independent. If v marks one side in each tree, L_F v=1 because every degree is odd. Consequently U is the component constants when c is even, and contains one extra basis vector v when c is odd: the equation L_F x=(Σx)1 has only the component-constant solutions for Σx=0, and the other coset has parity c.

The form β is well defined because changing either lift by twice a vector leaves its value unchanged modulo 2. It is alternating and kills 1 because A1=0 integrally. In the basis of component indicators u_i, the entries β(u_i,u_j) form the adjacency matrix of an arbitrary simple even-degree graph G on c labels. In the odd case the additional column β(u_i,v) can be any vector q of even weight. There are no other restrictions from alternation and the prescribed radical. For the Smith claim, split off the unimodular blocks of the alternating form A over the 2-adic integers by unit-pivot congruence. The remaining block is divisible by 2 and its reduction after division is β in the induced kernel coordinates. Thus rank β is exactly the number of Smith entries of valuation one. On an h-dimensional space with a specified nonzero radical vector, the available alternating ranks are exactly 0,2,…,h−2 when h is even.

## Realize the prescribed digits without changing one zero edge

Inside each tree component, its complementary graph has even degrees (the component order is even and the tree degrees are odd). Give the complement any Euler orientation, so the internal contribution balances at each vertex. Partition the vertices of each component into pairs. Designate one pair (p_i,r_i) with v(p_i)=1 and v(r_i)=0, which is possible in every component.

Between components subdivide the cross rectangle into 2-by-2 pair blocks, taking rows in one component and columns in the other. The default block is
```
 +  -
 -  +
```
with the negative transpose in the reverse block. Every row and column sums to zero. Orient G as Euler circuits. On an arrow i→j, change the one block of designated pairs, written from i to j, to
```
 +  +
 +  -
```
with p first in each pair. This sends a net flow of 2 from p_i to p_j and none at either r, so the Euler orientation ensures balance. Its total block sum is 2, giving the desired β(u_i,u_j)=1. Each active incident block contributes one to β(u_i,v), since its nonzero column sum lies at p_j, where v=1; even degree makes the entire extra column zero. (Internal contributions vanish for u_i because the internal field is balanced.)

For odd c and nonzero prescribed q, pick a center i outside its support, possible since |supp q| is even. Pair up the labels in the support. Whenever both edges from i to a target pair j,k belong to G, require their Euler traversal to pair them at i. These disjoint local pairing prescriptions are compatible: complete the pairing of half-edges at all vertices, then orient the resulting closed trails. The two active arrows in each prescribed pair now point opposite ways at i.

For each target pair j,k, reverse a directed four-cycle going from p_i via a vertex of one target to r_i, and back through a vertex of the other target. If a center-to-target block is active, its second column supplies a directed two-edge path in just the needed direction or its opposite according to the Euler orientation. A default checkerboard supplies a path in **either** direction, through its two separate columns. Thus the cycle is available because two active arrows were made opposite, and otherwise the default block fills the needed direction. Distinct target pairs use disjoint cross blocks, so all cycles can be reversed. Each reversal preserves vertex balance and the total flow between each pair of components. In the divided form it toggles β(u_j,v) and β(u_k,v) because each target sees the two different v-values at p_i and r_i; the center sees two cancelling entries for each target and its own value does not change. This produces exactly the desired column q.

On six vertices with a fixed missing matching, the first binary digit is therefore always rank two, but the mod-4 layer realizes all eight possibilities: the component graph is empty or a triangle, independently of the four even-weight choices of extra column. Direct enumeration of all 4,096 orientations of the supported edges confirms the prediction.

## Dictionary

The real norm calculation can discard directions and work with the missing forest. The mod-2 matrix can also discard directions. The next digit cannot: it reads signed flow between components, plus in the odd-component case a checkerboard read. Those reads are not merely sensitive to orientation; they realize the full alternating matrix space allowed by the common balance vector.
