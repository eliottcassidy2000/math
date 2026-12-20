# A partial flip layer's moment budget is exactly a Boolean degree deficit

The [single- and two-flip moment law](https://github.com/eliottcassidy2000/abstract-structures/blob/552d2be57e088b9b53952c26cf90fd2430880601/abstract-concepts/gilbreath-single-layer-flips-moment-budget.md) admits an exact translation for arbitrary subsets of one layer.

At depth d, reverse the comparison sign on a nonempty proper subset of gates at height h, and keep all other layers' signs positive. There are n+1=d−h+1 eligible positions j=0,…,n. Let b_j∈{0,1} specify the subset, and let P be the degree-≤n polynomial interpolating P(j)=b_j. Then the number of degrees still canceled before the first failure is exactly

    h+n−deg P = d−deg P.

Here a first failure at degree k means all polynomials of degree <k vanish under the apex operator but some polynomial of degree k does not. Equivalently, the extra cancellation above height h is the exact degree deficit of a symmetric Boolean function on n variables. In particular it is **O(n^0.548)** for every proper flip subset, by [von zur Gathen and Roche's two-value polynomial theorem](https://cosec.bit.uni-bonn.de/fileadmin/user_upload/publications/pubs/gatroc97.pdf). This is sublinear in the remaining depth, independently of how many gates are reversed. The result is a structural upper bound on the formal signed model, not a prime-gap realizability result.

## Proof

Write z for the shift. The all-positive operator is (z−1)^d. On the one modified layer, each flipped gate subtracts twice its original contribution. Because all preceding and subsequent layers are unchanged, the apex operator becomes

    (z−1)^d − 2(z−1)^h Q(z),
    Q(z)=Σ_j (−1)^(n−j) binom(n,j) b_j z^j.

For any k≥0 with k≤n,

    Q^(k)(1) = (n)_k (Δ^(n−k) P)(k).

Indeed differentiating z^j supplies (j)_k and (j)_k binom(n,j)=(n)_k binom(n−k,j−k); the remaining alternating sum is the forward difference. If s=deg P then all derivatives of order k<n−s vanish, and the derivative at k=n−s is a nonzero constant finite difference times (n)_k. Thus Q has a zero of order n−s at one. Since P is nonconstant, h+n−s<d, so the original (z−1)^d cannot cancel that first remaining term. A shift polynomial with exactly that order of vanishing annihilates all lower-degree input polynomials and not the monomial of the order itself, by the degree-lowering action of z−1.

The interpolating degree is also the ordinary multilinear degree of the associated Boolean function that depends only on Hamming weight: symmetrizing its multilinear representation identifies the monomial orbit sums with the polynomials binom(j,k). This is why the existing Boolean degree theorem applies exactly, rather than by analogy.

## Exact width-16 example

Take n=15 and reverse j∈{5,6,9,10}. The nonzero coefficients of Q are (3003,−5005,5005,−3003). Their zeroth, first and second moments are zero, and their third moment is −60060, so the first lost degree is h+3. A full reversed layer is excluded: it multiplies the apex operator by −1 and preserves the original cancellation order d.

No claim is made that these four particular fold reversals occur in a consecutive-prime triangle.
