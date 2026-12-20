# Exact leading layer of the endpoint-conditioned terminal bank

[Euler](https://github.com/eliottcassidy2000/math/blob/58d5e0fd52607cb923e901089cb1056a49f6d919/research/euler-gilbreath-terminal-parity-telescoping-mode.md) finds the shortest conditional Fourier support of length 2L−1. [Shannon](https://github.com/eliottcassidy2000/math/blob/a33efa61776dec488300c10781ed17419e4cc72f/research/shannon-gilbreath-endpoint-marked-exact-audit.md) evaluates the exact zero probability with the endpoint mark. Here is the multiplicity and leading TV constant for every partial bank.

Take n dyadic, 2≤k≤n terminal parity reads, B the smallest power of two ≥k, and L=n/B. Condition on both residue endpoints, and let the n−1 interior signs be independent with mean β. Put

    m = B / ceilpow2(B−k+1) − 1.

Exactly m conditional characters use the minimum 2L−1 interior inputs. They are jointly independent fair signs under the uniform endpoint slice. Consequently, for fixed k and either β→0 or L→∞ with fixed |β|<1, the TV distance from uniform on that slice is

    (1/2) |β|^(2L−1) E|S_m| + O_k(|β|^(2L)),

where S_m sums m independent fair ±1 signs. An explicit upper bound on the absolute remainder is (1/2)√(2^(k−1)−1−m) |β|^(2L). When the endpoints agree with fixed sign s, the zero-bank probability is

    2^(1−k) [1 + s m β^(2L−1) + O_k(|β|^(2L))].

In particular m=1 at k=B/2+1 and m=B−1 at k=B. The leading constant grows like √(m/(2π)) for the full dyadic bank, but jumps only when B−k+1 crosses a power of two.

## Why the shortest masks are a star

After the endpoint is fixed, the non-apex bank consists of the last k−1 Pascal rows on the first n sites, with site 0 fixed. Pooling across the L repeated blocks sends it to the rows with exponents B−k+1,…,B−1 on B lanes. Over F₂ their span is exactly the degree-less-than-B polynomials divisible by (1+X)^(B−k+1). Each is even-weight. The marked lane 0 has only L−1 interior inputs, and every other lane has L. Thus a nonzero character can use as few as 2L−1 interior inputs only if its lane mask is 1+X^j with 1≤j<B. Over F₂ the multiplicity of the root X=1 of 1+X^j is exactly 2^v₂(j), since the remaining odd factor has a simple root. The ideal condition is therefore that j is divisible by ceilpow2(B−k+1). These m masks are linearly independent because each has its own nonzero lane j away from 0. They are a star of marked pairs, not all pairs. Under the uniform slice their character values are independent. On the actual model all their expectations are sβ^(2L−1) (in fixed-endpoint coordinates). Every other nontrivial character has at least 2L interior inputs. Fourier inversion, the triangle inequality for the leading signed density, and Parseval on the remainder give the stated formulas. For unequal endpoints the TV result still holds, while the all-zero event is impossible.

This is an exact Pascal-structure calculation and an independent-residue probability law. It does not assume or imply that consecutive prime residues obey the law.
