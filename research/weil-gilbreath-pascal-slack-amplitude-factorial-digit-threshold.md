# A one-digit threshold for recovering Pascal slack from the factorial amplitude

The [positive slack response](https://github.com/eliottcassidy2000/math/blob/e6149ae2215f80e7800de1bc058de43d7012cfe2/research/gilbreath-pascal-factorial-multiplier-exact-slack-response.md) writes the change in the normalized leading amplitude as the scalar H=Σ_(n≥2) ε_n K_n. Despite compression to one number, H can recover the entire infinite integer slack word. There is a sharp one-digit change in two adjacent natural alphabets:
- When 0≤ε_n≤n−2 at every step, all words have different amplitudes. Their amplitudes form a compact measure-zero set of Hausdorff dimension one.
- When 0≤ε_n≤n−1, the amplitudes fill the entire interval from 0 to Σ_(n≥2) (n−1)K_n, and distinct words can give the same amplitude.

Both conclusions concern legal nonnegative slacks in the recurrence, not uniqueness or occurrence of actual prime patterns.

## The gap law

As in the source, write a=1/e, b=1−a, J(w)=Σ_(j≥1) w^j/(j j!) and
```
K_n = integral_0^1 (1−w)^(n−1) exp(−a J(w)) w^(b−1) dw
      / [Γ(b)(n−1)!].
```
For W_n distributed proportionally to the positive integrand, one has
```
n K_(n+1) / K_n = 1 − E W_n,
E W_n ≤ b/(n+b),       E W_n = b/n + O(n^(−2)).
```
The upper bound follows by comparing a Beta(b,n) variable before and after multiplication by the decreasing weight exp(−aJ(w)); its covariance with w is nonpositive. The expansion follows from exp(−aJ(w))=1+O(w) and the first two beta moments. In particular
```
1/(n+b) ≤ K_(n+1)/K_n < 1/n.
```

With the smaller alphabet, the total tail after n is T_n=Σ_(j>n)(j−2)K_j. Telescoping gives
```
K_n−T_n = Σ_(j≥n) [K_j − j K_(j+1)]
         = Σ_(j≥n) K_j E W_j
         ∼ b K_n/n.
```
The j=n term gives the displayed equivalent; the rest is O(K_n/n²) by the ratio bounds. This is the exact minimal separation between two words whose first difference is a single unit at digit n (choose opposite extremal tails). In particular the first differing digit cannot be concealed. The proof uses the actual reciprocal response, not a positional approximation.

There are (n−1)! prefix cylinders through digit n. Each lies in an interval of length T_n=O(K_n). Their total length is O((n−1)!/Γ(n+b))=O(n^(−b)), tending to zero. For the lower bound on dimension use the independent uniform measure on each digit. For sufficiently large n the gaps δ_n=K_n−T_n decrease strictly, by the asymptotic just proved and the ratio bounds. An interval of length r with δ_n≤r<δ_(n−1) meets at most one level-(n−1) cylinder (at most two also suffices), since distinct smaller-alphabet prefixes first differ at some digit j≤n−1 and hence have gap at least δ_(n−1), for n sufficiently large. Its mass is O(1/(n−2)!). By K_n∼1/Γ(n+b), this is O_s(r^s) for every s<1, using δ_n∼bK_n/n and Stirling. The mass distribution principle gives dimension at least every s<1.

## One more admissible digit fills the gaps

For the larger alphabet, let U_n=Σ_(j>n)(j−1)K_j. The first two terms already exceed K_n:
```
U_n / K_n ≥ n/(n+b) + (n+1)/[(n+b)(n+1+b)] > 1.
```
The last inequality is equivalent to (1−b)(n+1)>b², valid for n≥2 and b=1−1/e. Hence the n possible digit intervals [d K_n,d K_n+U_n], 0≤d≤n−1, overlap and cover their entire hull. For any point in the global hull, choose such a digit and repeat on the translated remainder. The remaining tails tend to zero, so the choices represent that point. Strict overlap at any digit gives two representations after choosing continuations in the two corresponding hulls.

The [curried Pascal boundary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) separates retaining a whole response from retaining one observation. The [marked path/jet atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-path-jet-comparison/README.md) warns that a scalar does not ordinarily invert a sum without support restrictions. The [reciprocal exterior budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/reciprocal-exterior-budgets/README.md) suggests comparing the next digit with its entire tail, which becomes the exact test here. Finite-precision amplitude data cannot recover arbitrary late digits, and none of these facts estimates prime-fold divisibility runs.
