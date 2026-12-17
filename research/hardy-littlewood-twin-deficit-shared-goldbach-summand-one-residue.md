# One shared Goldbach summand, in one residue class, suffices for the twin deficit

The [additive test using two twin starts](https://github.com/eliottcassidy2000/math/blob/e8e3f5870c152d37ad1d34cb390541f80e86d820/research/hardy-littlewood-twin-deficit-from-goldbach-sums-of-twin-starts.md) can replace one of them by an ordinary prime, saving one prime condition. This yields a **three-prime** test on just **one** of the two allowed classes mod 6. It is a shared-summand Goldbach condition, not ordinary Goldbach and not ternary Goldbach.

Fix either (r=0) or (r=4), and for (N\equiv r\pmod6) let
```
G(N) = #{q prime : N−q and N+2−q are both prime},
B_r(X) = ∑_{N≤X, N≡r (6)} G(N).
```
Put (s_2=2C_2). Then **(B_r(X)\sim s_2 X²/(4\log³X)) is equivalent to the twin main term**, with either one residue class by itself. Below is also a sufficient almost-all-(N) conjecture for this aggregate. No three-prime main term is proved.

## Unconditional comparison to the integrated twin count

For (p>3) a twin start, (p\equiv5\pmod6). Thus the ordinary prime (q=N-p) belongs to the one reduced residue (c=r-5\pmod6) (one of 1 or 5), independent of p. Let (A(t)) count twin starts through t. The fixed-modulus prime number theorem gives, uniformly for (X/\log²X\le y\le X),
```
π(y;6,c) = y/(2 log X) (1+o(1)).
```
Summing this at (y=X-p) gives
```
B_r(X) = [1/(2 log X)] ∫₂ˣ A(u)du + o(X²/log³X).
```
Indeed (p=3) costs O(X), and the remaining terminal range (X-p<X/\log²X) costs at most (A(X)\pi(X/\log²X)=O(X²/\log^5X)) in the actual sum; in the approximating sum it has the same bound. For the main-range uniform o(1), use the unconditional twin sieve upper bound (A(X)\ll X/\log²X), so the main scale is at most (X²/\log³X). The [integrated-count inverse](https://github.com/eliottcassidy2000/math/blob/ef07578a098bfca71f68c9216e4ccfff38e97e61/research/hardy-littlewood-triangle-deficit-averaged-and-erased-riesz-window.md) now gives equivalence; at the level of limits this is just differencing the integral over neighboring multiplicative intervals and squeezing with monotonicity of A. The unconditional comparison means this triple test has the same unresolved mass as a Riesz-weighted twin count, not that it gives an unconditional asymptotic.

## A concrete open input: simultaneous Goldbach decompositions

For fixed N the forbidden positions modulo a prime (ell) are (0,-2,N) in the p-coordinate. Let (S_3(N)) be the product of ((1-\nu_\ell(N)/\ell)/(1-1/\ell)^3). The local factors at 2 and 3 are 4 and 9/8 on each of the two stated classes, and all factors at primes at least 5 are positive. The conjectured order of (G(N)) is (S_3(N)N/\log³N). It is sufficient for this to hold uniformly up to additive (o(X/\log³X)) outside any (o(X)) sums (N\le X) in the **one** chosen residue class.

For a prime (ell\ge5) and uniform independent (p,N) mod (ell), the events that (p,p+2) avoid (ell) and that (N-p) avoids (ell) are independent. Thus the mean of the factor in N is exactly the local twin factor. At (ell=2,3), the product of the fixed factors on this progression is (9/2), versus (3/2) for the twin product. CRT therefore gives mean (3s_2) *within* the residue class (or (s_2/2) in an average over all integers after multiplying by its density (1/6)). The finite-product argument passes to the full series as in the [parallel-quadruple mean](https://github.com/eliottcassidy2000/math/blob/18b975f1572787ac7538ddfabfc41dc9b765d951/research/hardy-littlewood-triangle-deficit-from-almost-all-parallel-quadruples.md): only primes dividing (N(N+2)) disturb the generic factor for (ell\ge5), each by O(1/ℓ). The two translated divisor-product majorants have bounded moments of every fixed order, and the average log-tail tends to zero. Consequently the mean of the predicted counts below X is (s_2 X²/(4\log³X)) after summing over the class.

Finally the same [three-form Selberg bound](https://www.cambridge.org/core/journals/forum-of-mathematics-sigma/article/on-the-hardylittlewoodchowla-conjecture-on-average/C19085D31D180641DCE8C6208B5061DA) controls discarded sums. The sieve uses the roots of the three signed factors above, so signs do not change it; prime values smaller than its threshold are handled separately. For (N\ge\sqrt X), (G(N)\ll S_3(N)X/\log³X+1). For smaller N the trivial bound costs O(X) in total. An exceptional set of relative size δ therefore costs (O(X)+O_k(δ^{1-1/k}X²/\log³X)) for any fixed k>1, by the singular-series moment bound. The predicted counts on those sums obey the same estimate.

In Goldbach language, knowing separate counts for N and N+2 does not count their shared prime q. That aligned occurrence is exactly the fixed gap which remains open.
