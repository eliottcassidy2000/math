# One-cell Rule 90 readouts: the full recurrence and mixed-period costs

The [minimum 27/81 clock result](https://github.com/eliottcassidy2000/math/blob/8975bb5f1e82ced886e6afcbd8ac72d4e2a499c1/research/rule90_minimal_ring_exact_27_81_clocks_20261213.md) distinguishes a single autonomous state from an arbitrary periodic trace. A one-cell read of a circulant gives a general criterion, including repeated roots on even rings. For the 36-step Selfridge comparison see the [marked register](https://github.com/eliottcassidy2000/abstract-structures/blob/2430e8d915adfb9c5af918bc0c322303adcd490c/abstract-concepts/moore-petersen-fermat-pollock-sierpinski-marked-register.md).

**All scalar traces are exactly the recurrence space.** For any binary circulant A on n sites, let μ_A be its operator minimal polynomial. Every time series y_t=e₀ A^t v satisfies the recurrence μ_A. Conversely, if e₀ g(A)=0, then every site row annihilates g(A), by applying spatial shifts and using commutation. Thus g(A)=0. If D=deg μ_A, the first D observation rows are independent, so every assignment of the first D bits is supplied by a seed and the recurrence then determines all later bits. Every allowed trace has exactly 2^(n−D) seeds. This includes nonsemisimple rings and takes no Fourier-orbit choices.

In particular, a binary target word w of period dividing L is realizable if and only if its own least monic recurrence divides μ_A. The universal L-word condition is X^L−1 | μ_A, since the delta word with a single one per period has least recurrence X^L−1 (any L distinct shifts of it are independent). The statement concerns an exact time series at a marked cell, not merely a divisor of one orbit period.

**Mixed periods on Rule 90.** Write the spatial size as n=2^b h with h odd. In the algebra of shifts, X^n−1=(X^h−1)^(2^b). Over a splitting field, each spatial root z belongs to a local component of thickness 2^b; Rule 90 evaluates f(X)=X+X⁻¹. For any nonzero temporal eigenvalue f(z), z≠1 and f'(z)=1+z⁻² is nonzero. The local nilpotent thickness for that temporal eigenvalue is therefore exactly 2^b. Combining several spatial roots with the same temporal eigenvalue takes the maximum thickness, not the sum. It follows for **every odd m** that the least ring for universal words of period 2^a m is exactly 2^a times the least odd ring for universal m-words. This also multiplies the least ring for a fixed word when its least recurrence divides X^(2^a m)−1 and its greatest repeated-root exponent lies in (2^(a−1),2^a]; the odd factor is then chosen using just that word's odd spectrum, rather than all temporal modes.

| Temporal word requirement | Least ring |
|---|---:|
| All words of period dividing 9 | 315 |
| All words of period dividing 36 | 1,260 |
| All words of period dividing 108 | 1,747,620 |
| All words of period dividing 324 | 360,287,970,189,639,660 |

Here the bases 315, 436,905, 90,071,992,547,409,915 are the odd lcm values for temporal 9, 27, 81 in the cited proof. The least ring above is decimal integer arithmetic, not a simulation of that many sites. In particular a 252-site autonomous clock at period 36 does not suffice for the universal one-cell output. No restriction on arithmetic cover multipliers follows.
