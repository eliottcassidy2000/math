# All-one Pascal lifts: the full weight enumerator and number of minimizers

**PROVED.** The [all-length minimum from a single Pascal trajectory](https://github.com/eliottcassidy2000/math/blob/39150da0676aff1d97f6ba7a1848081a05e8148f/research/erdos-gilbreath-pascal-all-one-simultaneous-exact-minima.md) can be refined to count every lift by mass, including every minimum witness, without enumerating the 2^j initial assignments.

For j<q, where q is the next power of two, put k=q−1−j. On N complete phase periods the minimum is N·2^popcount(k). The **exact number of minimizers** is
```
2^E, where E = sum over 0 ≤ b < log₂(q) with bit b of k zero
                       of 2^popcount(k mod 2^b).
```
At j=9, q=16, k=6, the minimum is 4N and **exactly 32 distinct lifts** attain it, including the canonical Pascal trajectory.

## Full polynomial, including a short or incomplete period

Write n=L+j and let w_i count appearances of phase i in the n positions (some costs may be zero). The argument in the all-length minimum note identifies every finite lift uniquely with a length-q phase of exact (1+X)-valuation k. In the short case, the completion to q is unique: each missing bit is solved from the next (monic) output equation set to one, and that suffices for the cyclic equations. A zero phase weight therefore does not produce spurious double-counting.

At each phase position install two weights P_i(0)=1 and P_i(1)=x^(w_i). Summing the product of the weights over exact-valuation words gives the ordinary mass enumerator. To evaluate, split phase indices into halves of length s. Valuation k<s requires the XOR of the halves to have valuation k. At a paired coordinate, replace its low-bit polynomial by
```
P_i(0)P_(i+s)(0)+P_i(1)P_(i+s)(1)
```
and its high-bit polynomial by
```
P_i(0)P_(i+s)(1)+P_i(1)P_(i+s)(0).
```
Recurse at unchanged valuation. For k≥s the halves agree, so use the two diagonal products separately and recurse at k−s. At length one the exact-valuation word is 1, so return its polynomial. There are O(q) polynomial operations; this is not a claim that polynomial arithmetic itself takes constant time. Replacing each polynomial by its lowest exponent and the coefficient at that exponent computes the minimum and its multiplicity in O(q) paired cost-and-count operations.

At the dyadic endpoint j=q, the phase valuation chart is not used: the q chains alternate. A chain of length ℓ contributes the factor x^floor(ℓ/2)+x^ceil(ℓ/2), with coefficient two if ℓ is even. Multiply the q factors.

## Complete phases

With equal positive phase costs N, a low valuation bit at the current highest position means a minimum lifted XOR word of weight 2^popcount(lower valuation bits). Each of its ones can be placed in either half, and each zero must lift to two zeros at the minimum. This adds exactly that weight to the exponent of the count. A high valuation bit forces identical halves and leaves the count unchanged. The unit phase has a unique exact-valuation word. Iterating gives the stated E.

Equivalently, for unit phase costs define F(q,k;x) as the complete phase enumerator. Its two scalar recursions are
```
F(2s,k;x) = (1+x²)^s F(s,k;2x/(1+x²))  for k<s
F(2s,k;x) = F(s,k−s;x²)                 for k≥s
F(1,0;x)=x.
```
The rational notation expands to a polynomial. This separates uniqueness of a chosen Pascal optimizer from uniqueness of the mass minimum. It is a count of abstract binary lifts, not evidence that actual prime edges follow one.
