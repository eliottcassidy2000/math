# The first degree-p carry beyond the short Project 11 logarithm

This extends the [head-only short shear](https://github.com/eliottcassidy2000/math/blob/c50ff3aedd12ff2009da7a834943953d97acd785/research/project11_third_shear_short_head_derivatives_logarithmic_normal_form.md). Below degree p the positive derivative increments enter independently and linearly. At degree p the split between head inputs reappears in digit one, and the preceding **input** positive digit reappears in each higher carry. In particular, an order-zero head read no longer implies all derivative rows at the cutoff p. These are exact results on a specified Teichmüller specialization of the source, not a full product-space certificate.

## Ghost calculation through total degree p

Work at odd prime p and choose a=1 or −1. Add [a], finitely many head Teichmüller increments [h_i], and a Witt increment with coordinates (u_0,u_1,…). Put h_0=u_0, set S=∑_i h_i including i=0, and let Z_j denote the output digits. Truncate at ordinary total degree p in all head and positive increment variables. Let L(t)=∑_(1≤k<p) (−1)^(k−1)t^k/k. Then, modulo p,
```
Z_0 = a+S,
Z_1 = u_1 − a L(S/a) + (∑_i h_i^p − S^p)/p,
Z_j = u_j − a L(S/a) + ∑_(1≤k<p) u_(j−1)^(p−k) S^k/k     (j≥2).
```
The division by p in digit one is performed on the integer polynomial before reduction. It is the negative of the usual first Witt addition carry for the small head inputs. In higher digits the new degree-p term is independent of the partition of S but is not determined by S alone if the positive increments are allowed.

**Proof.** Compute the integer Witt addition polynomials before reducing. Each positive output digit has zero constant term. In ghost j, terms involving positive output digits below j−1 have degree at least p² and do not contribute. In digit j−1, whose p-th power is the remaining term, only its linear part matters: u_(j−1)−S, since a=±1. For 1≤k<p, binom(p^j,k)/p^j ≡(−1)^(k−1)/k mod p, giving the common logarithm. In the first ghost the degree-p head coefficient from (a+S)^p is S^p, giving the first formula. For j≥2 the remaining degree-p numerator, after taking out p^(j−1), is
```
u_(j−1)^p − (u_(j−1)−S)^p − binom(p^j−1,p−1) S^p.
```
Its pure S^p part divided by p vanishes mod p since binom(p^j−1,p−1)≡1 mod p² (each factor is −1 mod p²). The mixed terms divided by p reduce to the displayed sum. The argument works at any retained depth and explicitly preserves the quotient-before-reduction order.

## The first exact counterexample to head-derivative elimination

In the third [sig frame](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M57832.lean#L19-L23), specialize the three original input Witt vectors to Teichmüller vectors and the named unit to 1. The first coordinate tape is [w]−[1] with w=U^e V. In [M01690](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M01690.lean#L13-L23), take the Taylor increment on that tape to be (u,0,…). Let
```
P = X_1 − L(−X_0−1).
```
With a=−1, S=w+u, the degree-p image of P is precisely (w^p+u^p−(w+u)^p)/p. At u=0 this image is zero. But its coefficient of u is −w^(p−1), nonzero, with physical U-order e(p−1). Hence the zero-head-derivative row sees nothing in the window and the first head-derivative row can violate the support bound: choose a target unnormalized order G>e(p−1)+λ, where λ is the permitted lowering per head derivative. This does not assert that the original parameters produce this particular P or threshold. The statement concerns the sufficiency of a specialized short-window test.

Below p the full independent differential increments instead give the triangular coordinates Z_j=u_j−aL(S/a); fixing the positive derivative monomial leaves a function of w+u for each head. The earlier support argument applies separately to each fixed multi-index: reducing head order a lowers the nonzero physical exponent by at most ea and the native allowance scales by e+m+1. At degree p the split-input carry is not a function of S alone, as is seen by comparing the split (w,u) with (w+u,0). That is the exact first obstruction; the term is not recovered by a better coefficient bound on the old rational logarithm. At positive depths it is also necessary to retain the previous input digit to evaluate the new higher-order term. The small ordinary jet is not claimed to see the entire p^m-dilated lifted pivot.

## Replay and older transferable motifs

[Replay](../04-computation/project11_witt_degree_p_shear_carry_replay.js) computes exact integer ghost polynomials under 700 independent scaled-line substitutions, across five primes and four retained positive depths; 21,840 coefficients were checked.

- [March tribonacci Newton power sums](https://github.com/eliottcassidy2000/math/blob/32b4c109a71562ba5247d0a556dc8429f7a4e54f/04-computation/newton_power_sums.py) distinguishes a power-sum recurrence from its initial marks. Here sharing a lower-degree logarithm does not fix the first exceptional prime-width coefficient.
- [July cubic Pascal response ladder](https://github.com/eliottcassidy2000/math/blob/608d9078a16f7a8eb40d8f601f59e1b55a94d886/01-canon/theorems/THM-2866-positive-factorial-difference-semiring-and-cubic-pascal-response-ladder.md) retains the mixed coefficients after polarization rather than reading only a diagonal response. Here the disappearing pure S^p term leaves a mixed carry invisible to the zero-translation row; no positivity estimate is imported.
- [October cursor/CM endpoint audit](https://github.com/eliottcassidy2000/math/commit/5ffa9ee1ecce8ecd6fd80d37c7ed408bddd77008) separates distinct actions from the realized object and from joint port order. The Witt analogue is that different input splittings with the same head need not have the same digit once the critical width is admitted.
