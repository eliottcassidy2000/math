# The exact multi-index exception rule for the full polynomial residue bank

In [Euler's dyadic Petersen comparison](https://github.com/eliottcassidy2000/math/blob/f09fe23fcf78865edb935e63737213c1e21e29a0/research/petersen-dyadic-frobenius-semigroup-one-exception.md), the 31 binary bond polynomials give a full degree-four residue bank, and a single omitted prime index is enough. The multi-index condition has a useful dual: small omitted indices can work **together even when neither works alone**.

For a prime p, degree bound B>=1 and field F_(p^f), suppose the bank is all nonzero polynomials of degree at most B. Let E be the set of forbidden prime factors of the exponent indices, and let m_E be the full E-primary part of p^f−1. Set ord_1(p)=1. Then an infinite allowed orbit exists exactly when
```
ord_(m_E)(p) > B.
```
In fact an element of order m_E suffices. In the other direction, for any element x of order m, the allowed exponent obtained by multiplying the full non-E prime powers of m kills its non-E part and leaves just order m_E' dividing m_E. The residue degree of that power is ord_(m_E')(p), at most the indicated bound if the inequality fails. Conversely, a number with no prime factor from E acts as a permutation of the subgroup of order m_E and leaves the degree unchanged. This proves the criterion using only the degree of a root of unity in a finite field.

## Full classification of minimal exception sets for the binary degree-four bank

At fixed f, each singleton {q} works iff the local order of 2 modulo the full q-part of 2^f−1 exceeds 4. For q outside {3,5,7}, any nontrivial q-part already works: q cannot divide any of 2^j−1 for j<=4. For the three small indices the exact singleton conditions are
```
q=3 : 6 divides f,
q=5 : 20 divides f,
q=7 : 21 divides f.
```
For example, the first powers with order greater than four are 9,25,49 respectively, with orders 6,20,21 (compute directly by reducing powers modulo these three small integers). Higher powers cannot reduce the order.

If no chosen singleton passes, all active indices must be among 3,5,7, with individual orders 2,4,3 respectively; indices absent from the field contribute 1. A pair can cross the bound only if it contains 7 and one of 3,5. Having both 3 and 7 active forces 6|f, in which case 3 alone already passes. Hence the **only inclusion-minimal exception set of size greater than one** is {5,7}, and it is minimal exactly when
```
12 divides f, but neither 20 nor 21 divides f.
```
No triple is minimal. At f=12, an element of order 35 has degree lcm(4,3)=12. Omitting 5 and 7 protects all its allowed powers, even though the 5-part alone has degree 4 and the 7-part alone degree 3. This complements [Weil's one-binomial truncation](https://github.com/eliottcassidy2000/math/blob/e63b9232a1e58cf33d2aba134b5a584ac2420b4a/research/weil-frobenius-binomial-truncation-exact-residue-degree.md) and the [noncommuting finite-ring no-go](https://github.com/eliottcassidy2000/math/blob/5a8f9ac10920265430e9aa048296850176463e21/research/finite-frobenius-rings-bond-tree-no-go-with-zero-divisors.md): this is a property of one local residue bank under an exponent semigroup, not an arithmetic Frobenius descent or an all-prime number-field lift.
