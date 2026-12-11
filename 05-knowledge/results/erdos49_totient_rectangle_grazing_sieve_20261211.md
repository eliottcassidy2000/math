# Erdős #49: a grazing improvement to the two-prime rectangle sieve

This follows the [square-root anchor sieve](https://app.slack.com/archives/C0CR5PHT4LR/p1796988093477299?thread_ts=1796855245.499679&cid=C0CR5PHT4LR). For large prime anchors (x<y=x+2sqrt(x)+U), (0 ≤ U ≤ sqrt(x)), the number of interior composites (x<n<y) with (x-1<φ(n)<y-1) is

```
O(1 + (U+2)^(3/2)/(x^(1/4) log^2 x) + x^(7/20)).
```

Below (y-x<2sqrt(x)-2) there are no nonsquare interior composites. The (3/2) grazing exponent comes from the thin allowed product window times the square-root width of the allowed divisor strip. For example (U=x^{2/5}) gives (O(x^{7/20})), instead of the previous (O(sqrt(x)/log^2 x)) uniform estimate. No lower bound on prime counts between the anchors is claimed.

If (Ω(n) ≥ 3), the smallest prime divisor is at most (n^{1/3}), so the totient defect is at least (n^{2/3}), too large. There are (O(1)) squares. For (n=pq), (p ≠ q), the strict lower totient inequality reads (n-x>p+q-2). Since (n>x), (p+q>2sqrt(x)), implying the below-threshold assertion. Near threshold we can overcount by integer pairs in the product slab (x+2sqrt(x)-2<pq ≤ y), of width (U+2). As (p+q<2sqrt(x)+U+2), ((p-sqrt(x))^2/p=p+x/p-2sqrt(x)<U+2), and (p has order sqrt(x)) (from (pq>x) and the upper bound on the sum). Use a single interval (I) cut out by that quadratic inequality, length (O(x^{1/4}sqrt(U+2))). The relaxed slab in that interval has area (A=(U+2) times the integral of 1/t on I=O((U+2)^{3/2}x^{-1/4})).

For positive integers (d_1,d_2 ≤ x^{1/1000}), impose (d_1 | p, d_2 | q). Summing the two floors with arguments (M/(d_1d_2 j)) for (d_1 j ∈ I) gives (A/(d_1d_2)+O(x^{1/3})). To verify the floor error, for each endpoint (M has order x) the second derivative scale is (λ of order d_1^2/(d_2sqrt(x))). Erdős–Turán and the van der Corput second-derivative test with (H = floor(x^{1/6})) give the bound
```
 O(N/H + N sqrt(Hλ) + λ^{-1/2}),where N = O(sqrt(x)/d_1) .
```
These three terms are (O(x^{1/3}), O(x^{1/3}), O(x^{1/4+1/2000})), respectively. The discrepancy bound controls the sawtooth sum by integration against its one-jump distribution function. The smooth sum versus integral has error (O((U+2)/(d_2sqrt(x)))=O(1)).

For squarefree (d) combine the (p)- and (q)-divisibility events for each prime dividing (d) by inclusion-exclusion. This gives main density (product over primes ℓ | d of (2/ℓ - 1/ℓ²)) and remainder (O(3^{ω(d)}x^{1/3})). Apply the standard [Selberg upper sieve](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/comment-page-1/) of dimension two with divisor support (D = floor(x^{1/3000})) (so (D² ≤ x^{1/1000})) and sifting primes up to (D). Both factors of every pair being counted are of size (order sqrt(x)), above the sifting limit. The sieve main term is (O(A/(log x)^2)); absolute errors are at most (x^{1/3+2/3000+o(1)}), using the standard divisor weights and the pointwise bound on (3^{ω(d)}). This is below (x^{7/20}). Hence only a block with even fewer intervening primes than this improved bound can contribute a positive surplus in this close-to-grazing range.
