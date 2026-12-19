# Sharp conversion cost for growing block width

Let C_k be the maximum ratio of the powerful part of a product of k consecutive integers to the product of their individual powerful parts. The [exact marked local formula](https://github.com/eliottcassidy2000/math/blob/8b6a089a71e601e1dfa2e5d86c1771d8a0d81205/research/erdos-367-935-sharp-marked-block-conversion.md) is C_k=∏_(p<k) p^(M_p−floor(M_p/p)), M_p=ceil(k/p). It has a sharp growing-width asymptotic:
```
log C_k = k log k − c k + o(k),
c = Σ_p (log p) [1/p² + 1/(p(p−1))].
```
The series converges absolutely. This resolves the conversion cost when the length is allowed to vary, not the all-start bound at any fixed length ≥3.

Indeed write x=k−1 and θ(x)=Σ_(p≤x) log p. By reading each prime in x!,
```
log C_k = log(x!) + θ(x)
 − Σ_(p≤x) log p [floor((floor(x/p)+1)/p) + Σ_(j≥2) floor(x/p^j)].
```
For primes p≤sqrt(x)+1 the bracket differs from x[1/p²+1/(p(p−1))] by O(1+log x/log p): separate exponents j≤log_p x, which each cost at most one, from the geometrically bounded remaining tail; the nested floor differs from x/p² by O(1). There are O(sqrt x) such primes even by the trivial count, so their total error is O(sqrt x log x). For larger primes the bracket is zero. Extending the corresponding convergent main sum to all larger primes costs O(x Σ_(j>sqrt x) log(j)/j²)=O(sqrt x log x). Now Stirling's formula and the prime number theorem θ(x)=x+o(x) give the result.

In particular the sharp loss is polynomial in a start size N when k log k=O(log N), and subpolynomial iff k log k=o(log N). If k∼α log N/log log N with α>0, the worst-case conversion factor equals N^(α+o(1)). This is a statement about the factor maximized over all starts at each given width. The CRT progression attaining it need not have a member in any designated interval of starts; the growing-width asymptotic does not assume such a member exists near N.
