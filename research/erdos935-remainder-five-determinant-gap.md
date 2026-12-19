# The remainder-five fourth-anchor branch has exponent 1/58

[The two-short-factor determinant bound](https://github.com/eliottcassidy2000/math/blob/e82f7454e76616ba800c8a6fbdd8d893d8293f36/research/erdos935-two-short-factors-determinant-gap.md) can retain the actual remainder menu instead of only its minimum valuation. The [exact adelic orders](https://github.com/eliottcassidy2000/math/blob/00b3ec118731e729cc0b98f27b6fd820a9d54866/research/erdos-935-threshold-twelve-interior-pack-exact-adelic-orders.md) are ACB, BCA, ABC, BAC with A and B referring to the singleton remainder menus 1 and 5, C the fourth-power anchor W⁴. In ACB and BAC the predecessor of C is A; in BCA and ABC it is B.

Fix a base exponent k≥3 and a singleton nonzero remainder r with 0<r<k. When the predecessor W⁴−1 has only positive valuations k-multiples or remainders r at valuations ≥k, each of the two linear factors inherits that same menu at every odd prime. Write each as a kth power times its coefficient; each odd coefficient part is exactly a (k+r)th power of a squarefree integer. Absorb the entire 2-primary part into the coefficient, or any fixed finite exceptional prime set to allow bounded discard. Writing v=k+r, the number of possible coefficients ≤T is O(T^(1/v)), by summing the convergent smooth-part factors. The tail bound is T^(1/v−1/k). The identical integral cross-determinant argument from the preceding checkpoint gives at most one W in a dyadic shell for each ordered coefficient pair. Thus the shell count is
```
O(T^(2/v) + Y^(1/k) T^(1/v−1/k)).
```
The balance T=Y^(v/(k+v)) gives O(Y^(2/(k+v))). Pass from root height Y to fourth-power height X to get O(X^(1/(2(k+v)))).

Therefore ACB and BAC contribute O(X^(1/50)), whereas BCA and ABC contribute **O(X^(1/58))**. The split relies on using the actual marked predecessor; knowing only that a short factor is 12-full erases it. It bounds starts on the exact integer rail but does not exclude an order or settle #935.
