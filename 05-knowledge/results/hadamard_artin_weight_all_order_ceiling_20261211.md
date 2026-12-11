# An all-order ceiling for actual Artin-failure weights

The [first ceiling layer](https://github.com/eliottcassidy2000/math/commit/b78bc9d7b244383cb40474277e6d6f5f2e1ac063) leaves an exact tie at d=c. It resolves on the next order, and all further tuned ties are described by one convergent inverse.

For h>0 let A(1+h)=sum_(q odd prime) log(q)/q^(1+h), and define h_*(u) by A(1+h_*)=u. The function A is strictly decreasing and runs from infinity to zero. Every prime budget is strictly below A; thus for h≥h_*(u) the target u is impossible. For h<h_*(u), the exact positive deficit determines the forcing address in the linked theorem.

## Exact inverse and the first three terms

Write A(1+h)=1/h+F(h). Near h=0, F is analytic, using the [Laurent expansion of the zeta function](https://dlmf.nist.gov/25.2) and the absolutely convergent prime-power correction:

    A(1+h) = −ζ'(1+h)/ζ(1+h)
             − sum_(q prime,k≥2) log(q)/q^(k(1+h)) − log(2)/2^(1+h).

With c=F(0)=−log C and c1=F'(0),

    c1 = γ² + 2γ₁ + (log 2)²/2
         + sum_(q prime) (log q)² sum_(k≥2) k/q^k.

In particular c1>0; already the first two Stieltjes terms have positive sum. For example the [defining sum](https://dlmf.nist.gov/25.2.E5) at 1,000 with integral comparison for the decreasing function log(x)/x bounds γ₁ within log(1000)/1000 of that approximation. The values from the companion replay give c≈−1.679155, c1≈2.7953, and e*=c²+c1≈5.615.

Set t=1/u. The analytic implicit function theorem applied at (0,0) to h=t(1+h F(h)) gives a convergent Taylor series for h_*. By Lagrange inversion,

    h_*(u) = sum_(n≥1) t^n/n [x^(n−1)] (1+xF(x))^n
           = t+c t²+(c²+c1)t³+O(t⁴).

In particular the d=c tie from the earlier note, namely h=1/u+c/u², is on the feasible side, not the impossible side. Its deficit is (e*+o(1))/u. More generally, on h=1/u+c/u²+e/u³, the target is on the feasible side if e<e*, and impossible if e>e*. At e=e* the convergent inverse, not an arbitrary truncation, gives the decision.

## Zoom at every order

Fix κ>0 and m>1 and approach the exact boundary from below by h=h_*(u)−κ/u^m. For u large this is positive. Differentiating A(1+h)=1/h+F(h) shows that its deficit relative to u is (κ+o(1))u^(2−m), by the mean value theorem. The exact prime address z=(h[A(1+h)−u])^(−1/h) therefore obeys

    log z = (m−1)u log u − u log κ + o(u).

If the resulting exact address is o(log log X), the moving log cost at primes p≡5 mod 8 is (2+o(1))z. Approaching with the plus sign is impossible. The earlier d=c tie is the m=3 case with κ=e*, giving log z=2u log u−u log e*+o(u). This takes place at the expensive side of the failure budget and says nothing about the Artin empty fibre.
