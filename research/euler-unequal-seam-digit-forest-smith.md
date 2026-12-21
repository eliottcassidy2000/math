# Unequal-height seams: the digit forest gives every Smith factor

Extend [Kaczynski's pairwise overlap criterion](./automorphism-tower-unequal-height-multirail-canonical-seam.md) to an explicit Smith algorithm for arbitrarily many paired rails. Let p be odd and use his heights T_i, defects e_i, and canonical reverse-read coefficients q_i.

Put w_i=p^e_i q_i modulo p^M_i, with M_i=T_i+e_i. This is an injective change of coordinates, including at a blind rail, since q_i is read modulo p^T_i. Rewriting the pair criterion gives exactly
```
w_i ∈ p^(2e_i) (mod p^M_i),
w_i ≡ w_j (mod p^D_ij),   D_ij = min(T_i,T_j)+min(e_i,e_j).
```
Indeed if e_i≤e_j and L=min(T_i,T_j), the untruncated overlap congruence is q_i≡p^(e_j-e_i)q_j mod p^L. If e_j≥L the right side vanishes modulo p^L by local divisibility of q_j, in agreement with the truncated criterion. Multiplying by p^e_i gives the formula. Each D_ij≤min(M_i,M_j), so neither side needs imaginary digits beyond its precision.

## Count the p^k-torsion, then recover Smith

At digit h≥0 keep the vertices with M_i>h; join i,j iff D_ij>h. Mark vertex i pinned whenever h<max(2e_i,M_i−k). Each connected component has one common digit; a component with a pinned vertex has digit zero. Let f_k be the total number of unpinned components over all levels. Then exactly
```
|bank[p^k]| = p^f_k.
# cyclic Smith factors of order at least p^k = f_k−f_(k−1).
# cyclic Smith factors of order exactly p^k = 2f_k−f_(k−1)−f_(k+1).
```
Proof: congruence modulo p^D is equality of precisely the first D digits. Being killed by p^k in w_i's cyclic slot is exactly having no digits below M_i−k. So every unpinned component on every level has p choices, independently as a set. Addition across levels can carry, which is why counting the torsion, rather than treating every component as a C_p factor, is necessary. The Smith assertions follow from f_k=Σ_s min(k,s) over the cyclic exponents s. Components only split or disappear as the graph tightens; a maximum spanning forest with edge weights D gives the same level components. A terminal top branch thus retains additional digits even when a lower branch is pinned. This gives a structural parallel to the retained path mark in tournament tilings and to nested Ferrers precision layers, not a transfer of dynamics.

## Actual composition when these are group receipts

For a finite group with p-primary center and such a center-to-abelianization diagram, let Z→A denote that map, and q be a canonical reverse homomorphism. It defines an automorphism g↦g q([g]) exactly when every 1+w_i is a unit in its rail: it is identity modulo Z and acts diagonally by 1+w_i on Z. The composition law on w is w+w'+ww' in each cyclic slot, where the extra p^e_i of precision is essential. On the subgroup with w_i∈p for all i, p-adic log(1+w_i) preserves valuations and all congruences (and exp reverses it), so the *actual principal receipt group* has exactly the Smith recipe above with the pin threshold also at least 1. This follows since log of the quotient of two principal units has valuation equal to the valuation of the difference of the units. The chosen representatives modulo p^M_i do not matter. In particular if every defect is positive, the whole receipt bank is already principal.

## Exact small replay

At p=3, for every sorted triple 1≤T_1≤T_2≤T_3≤3, all allowable defects, and every 0≤k≤T_3, direct counting of q under the original truncated pair criterion matched p^f_k (1,067 tests). The proof does not assume the actual group automorphisms realize every diagram automorphism, and therefore gives only the subgroup guaranteed by the diagram. No halting encoding is inferred.
