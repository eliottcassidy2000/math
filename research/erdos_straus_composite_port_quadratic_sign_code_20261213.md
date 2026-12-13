# A composite Straus port carries a quadratic sign code

The [divisor-square port construction](https://github.com/eliottcassidy2000/math/commit/fed8d9b015f6b6469695b4b4bb8193c06f18093c) extends verbatim to every positive q≡3 mod 4, prime or composite. Set a=(q+1)/4. For each divisor r of a², set the contact p≡−(4r)^(−1) mod q. All r are units since gcd(a,q)=1. Choose a factorization r=dt with t|d|a, put h=d/t,u=a/d, and take the other port q'=(4rp+1)/q. The congruence q q'≡1 mod 4d and q≡−1 mod 4d imply q'≡−1 mod 4d, so v=(q'+1)/(4d) is positive integral and the original Type II identity follows. Thus primality of q was not used to produce denominators.

Factor q=∏ℓ_i^(f_i) and write σ(x) for the binary vector of nonsquare indicators (x/ℓ_i). Let C be the binary linear code spanned by the vectors σ(b) for the distinct prime factors b of a. Then the exact set of sign vectors of *all* p contacts is the affine code
[
\sigma(-1)+C.
]
Indeed σ(p)=σ(−1)+σ(r), and every binary combination of generator vectors is realized by choosing each exponent of r to be 0 or 1. It is contained in a single Jacobi half-space: for every b|a the Jacobi symbol (b/q) is 1. For odd b this follows from q≡−1 mod 4b by reciprocity; for b=2, q≡7 mod 8. Thus the f_i-parity check gives Σ f_i σ_i(r)=0, and Σ f_i σ_i(p)=1. This is one parity equation, not the assertion that each prime factor of q sees the same Paley shore it would see on its own. Further checks are exactly the orthogonal complement of the code C. Prime ports give the zero code and recover the single Paley shore.

The exact multiplicity of a sign vector can be read without enumerating all contacts. If b^e exactly divides a with column v_b=σ(b), character orthogonality gives the number of divisor marks with σ(r)=c as
[
2^{-k}\sum_{y\in\mathbf F_2^k}(-1)^{y\cdot c}
\prod_{b^e\parallel a}\begin{cases}
2e+1 & y\cdot v_b=0,\\
1 & y\cdot v_b=1,
\end{cases}
]
where k is the number of distinct primes dividing q. Equal p-residues are not merged in this count. The simplification to 1 in the second branch uses the odd length 2e+1 of the allowed exponent interval. For a single nonzero column the odd and even multiplicities differ by precisely one.

At the missed prime p=3361, the successful composite port q=99 has a=25 and uses r=5. Over (3,11), σ(−1)=(1,1) while σ(5)=(1,0); the p signs are therefore (0,1). Of the five divisor marks r=5^j, exactly two lie on this extra sign sheet, while three have signs (1,1). Replacing 99 by either prime factor and treating it as an independent prime port misses that pattern. This explains the specific composite-port witness without asserting that a finite palette covers every prime.
