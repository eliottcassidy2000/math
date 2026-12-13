# The shifted inverse clock is universal on the parity-allowed words

Use the [shifted inverse norm](https://github.com/eliottcassidy2000/math/commit/79be4312ebb346e0f159eceff1640f9191fb2856), [one-cell recurrence atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/1d9298df48e44096fd0d0b8498ba38f4af946e5d) and [Fermat’s 36-period parity obstruction](https://github.com/eliottcassidy2000/math/commit/6248164995c4892db8f756c79f07fb75fa98de5e). The distinction is between a missing mode and a resource limit that disappears at a bigger ring.

Let k≥1, a≥0 and L=2^a3^k. Write M_k=ord(1+λ_k) for primitive λ_k of order 3^k in characteristic two. There is an exact one-cell characterization for shifted Rule 90 (=I+S²):

* A binary periodic word w of period dividing L is displayable on some ring only if the XOR of w on each congruence class of time modulo 2^a over one period is zero.
* **Every** word satisfying that restriction is displayable at one cell on the same minimal ring size that permits a single state of exact time period L: M_k if a=0, and 2^(a+1) M_k if a≥1. The initial seed varies with the word.

**Spectrum and minimal size.** A spatial eigenvalue z gives time eigenvalue 1+z²; time eigenvalue 1 would require z=0, never a root of unity. Higher ternary modes of exact order 3^j are available precisely when the spatial odd part is divisible by M_j. The inverse norm implies M_j|M_k for j≤k, so adding every nonconstant lower mode costs nothing. On a spatial ring with odd part h and 2-part 2^b, the local spatial factor at z has multiplicity 2^b in x^n−1. Since (1+x²)−(1+z²)=(x−z)², the shifted operator has local time Jordan length ceil(2^b/2). To supply temporal multiplicity 2^a it suffices and is necessary to take b≥a+1 for a≥1. For a=0 it suffices to take b=0. An exact period L needs the top odd-order mode and the maximum dyadic exponent, which can be placed in the same primary space at the stated size. Thus neither a smaller odd part nor a smaller 2-part can produce the whole class, even if one asks only for an exact clock.

**Actual cell words.** The parity condition is the linear recurrence with polynomial
```
K(t) = (1+t+…+t^(3^k−1))^(2^a).
```
Indeed its terms in characteristic two are spaced 2^a apart. It excludes precisely the primary part of temporal eigenvalue 1 and permits multiplicity 2^a on all other available roots of t^L−1. Restrict the state space of the stated ring to those primary modes and to lengths at most 2^a, i.e. ker K(T) for update T. Its minimal polynomial is exactly K by the local computation. If a smaller polynomial annihilated the named coordinate's read on this space, spatial translation invariance would make it annihilate every position, hence the full operator, contradiction. The one-cell read therefore has rank deg K on the space of K-linear-recurrent words. All K-recurrent words are realized. The obstruction remains for any linear spatial observer on any ring since the forbidden temporal eigenvalue is absent everywhere, not just on the particular coordinate.

At L=36 this recovers the 504-cell bound and says the four missing parity coordinates are the *only* restrictions at that size. At exact odd time 243 the shifted ring that supports one clock already supports every even-parity 243-word for a suitable seed; the full unshifted arbitrary-word minimum is much larger. This statement does not require or imply a rule for the least arithmetic Sierpiński multiplier.
