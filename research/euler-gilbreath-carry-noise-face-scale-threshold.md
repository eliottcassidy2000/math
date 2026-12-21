# The Gilbreath face tensor has an exact noise law and a square-root-scale threshold

The [exact generalized support hierarchy](shannon-gilbreath-carry-tensor-full-generalized-support-hierarchy.md) bounds worst-case unresolved *linear directions*. A complementary question is what independent raw-bit errors do to the same comparison-mask geometry. This is a finite observation model, not a stochastic model for consecutive primes.

At depth 2^k identify raw transitions with the vertices of the binary k-cube, and compare two tapes by their XOR error tape. Let each raw transition flip independently with probability ε∈[0,1/2]. The expected fraction F_k(ε) of changed ternary comparison locations is exactly
```
F_k(ε) = (1/2) E[1−(1−2ε)^(2^J)],   J∼Bin(k,1/3).
```
A random comparison location is a random face (choose 0,1,free uniformly in each axis), so the number J of free coordinates is binomial. The XOR of the 2^J independent errors on that face is nonzero with probability (1−(1−2ε)^(2^J))/2. The count is independent of the original tape, since the mask map is linear.

**Sharp transition.** For ε_k=2^(−k/3−λ√(2k/9)), with fixed real λ, the fraction tends to (1−Φ(λ))/2, where Φ is the standard normal CDF. Indeed on J−log₂(1/ε_k) ≤−k^(1/4) the conditional changed fraction tends uniformly to zero by a union bound, and on J−log₂(1/ε_k)≥k^(1/4) it tends uniformly to one half, since (1−2ε_k)^(2^J)≤exp(−2ε_k2^J). The intervening band has vanishing probability by the binomial CLT. In particular rates 2^(-αk) give limits 1/2, 1/4, 0 when α is respectively below, at, or above 1/3. This is a support-fraction threshold, not the minimum number of named sign reads for one apex.

**A paired witness is controlled by one exact overlap.** For faces P,Q, write sizes a,b and intersection size c. The signs S_P,S_Q of their induced error parities have covariance
```
(1−2ε)^(a+b−2c) − (1−2ε)^(a+b).
```
Their product cancels precisely the repeated errors on the shared vertices. Thus the first-moment threshold alone does not justify independence of overlapping comparisons; their exact second moment lives on the same tensor address. Adjacent or disjoint faces are not interchangeable merely because they have the same dimensions.

The finite expectation applies to synthetic faults in supplied top parities, can guide coarse certificate checks, and combines the previous face tensor with the arithmetic shared-index principle. It says nothing about arbitrary sign realizations, prime gaps, or an integer height bound at the Gilbreath wall.
