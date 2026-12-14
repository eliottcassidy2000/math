# Cap two protects indefinitely; cap three does not

**Deterministic absolute differences.** From any finite prefix of n≥1 nonnegative normalized gaps, one can append at most **2n−1** gaps chosen only from {0,3} and make the new apex at least two. With a general fixed odd C≥3, the same holds for {0,C}. In contrast, inside a global cap of two a prefix containing one odd gap protects every future apex: a height-two apex would require an all-even raw cone. A cap-two prefix with no odd gap is not protective, since one may choose the next divided input to make the Pascal apex bit one. Thus the threshold between a permanently protective finite prefix and no such prefix is exactly two versus three. The statement concerns arbitrary bounded integer continuations, not actual prime continuations.

This complements the [374-step adversarial renewal certificate for the real prime anchor](https://github.com/eliottcassidy2000/math/commit/430350728d4b5e52539ea533ff5c7a8854868b06): a long robust window can be real, but a method relying only on an arbitrary fixed upper cap ≥3 cannot protect the prime-3 boundary indefinitely. Below is also a finite-wheel-compatible version and the optimal universal single-step reserve condition behind [Euler's exact ceiling](https://github.com/eliottcassidy2000/abstract-structures/commit/83b1b281066d93939dfb5acea744db351bd423c6). [Exact replay](https://github.com/eliottcassidy2000/math/commit/489288d0c088d29b93f427928f9733291870cb57).

## Drive the parity strip to zero, then use the remaining integer height

Keep the first n spatial columns of the difference array, with boundary driver v_t at column n. Any finite word v_t in {0,C} is realizable by an appended raw word in {0,C}: the scaled binary array gives the driver bit at time t as the XOR of a Lucas submask of the first t+1 unknown raw bits, with coefficient one on the last. This map from raw bits to driver bits is unitriangular and invertible; do not confuse the freely specified driver with the final raw suffix.

Because C is odd, the parity state P of that finite strip evolves by
```
                    P(t+1) = (I+S)P(t) + e_(n−1) b_t
```
where S is the shift toward the left and b_t is the boundary parity. Over n steps the controller columns are the powers (I+S)^j e_(n−1), 0≤j<n. In right-to-left order these are unitriangular, so n controls can make the entire state even. If the left edge has already hit at least two at a positive time, stop.

If the resulting even state is nonzero, continue with driver zero. The first nonzero entry in that even state reaches the left edge unchanged after at most n−1 further steps: at its first possible arrival the cone contains it and only zeros. It is at least two. If the state at time n is entirely zero, the preceding state and last boundary input were all equal (each adjacent difference was zero), so that common height is either 0 or C. If it was C and n≥2, the left edge had already failed at positive time n−1. Otherwise it was zero, and one can replace the last control with a C-pulse followed by zeros; the pulse reaches the left edge at 2n−1. For n=1, an initial value at least two is kept by the zero control, and the other cases satisfy the same one-step bound. This proves the uniform time bound. The cap-two claim is the [maximum-symbol ancestry gate](https://github.com/eliottcassidy2000/abstract-structures/commit/90ad63ed54a83c21fe30e900de4178decedf39a8).

## Make the same construction pass a prescribed finite odd wheel

The specific {0,3} normalized continuation has physical gaps 2 and 8. Two successive such gaps cover all three residues mod 3, so it cannot be a consecutive-prime tail above 3. This obstruction should not be ignored. Fix an odd Q≥3, a multiple of all primes in any prescribed finite odd wheel. Use raw normalized gaps in {Q−1,2Q−1}, so their positive physical gaps are 2Q and 4Q. Set the first raw bit arbitrarily, take **one** initial step, and then the remaining boundary trace can be programmed arbitrarily in {0,Q}, by the same triangular binary argument (the common offset Q−1 cancels at the first difference). From that state the control proof gives a failure after at most **2n** appended gaps total. The physical offset tape of the extension is constant modulo every prime of the prescribed wheel.

For conditional prime realization, begin with any *globally admissible* finite prefix of offsets. Enlarge Q to include all odd primes up to 3n+1. The tail does not add an occupied residue class at these primes (it stays in the last old position's class), and no larger prime can be covered by at most 3n+1 forms. The whole extended pattern is therefore admissible. The usual separate auxiliary primes can force each unwanted in-span odd site composite, so Dickson implies that **translations** of this pattern occur as consecutive primes. This cannot hold the original starting prime fixed, and for a prefix literally containing the initial primes its translated offset set may already be inadmissible. Hence this conditional statement is not a counterexample to the anchored Gilbreath conjecture.

## The exact universal one-step reserve is smaller than the old sufficient bound

Let an antidiagonal be a nonnegative prefix of total A followed by a binary tail with B ones (arbitrary extra zeros allowed). Then the hypothesis
```
                             B ≥ max(0,2A−2)
```
suffices for *every* appended gap x≤A+B+1 to give a complete new antidiagonal, and no larger x can do so. This is the optimal universal threshold based only on A and B (not the exact threshold for every individual word).

Write z for the moving height after folding the prefix. For x≥A the prefix merely subtracts, giving z=x−A. For x<A all prefix heights stay at most A. Thus z≤B+1 under the stated B condition (for A=0,1 this is immediate). Every earlier prefix height is ≤z+A by the absolute change bound. Delete tail zeros to lower-bound the sum of the new heights beginning at z: if z=0 this sum is floor((B+1)/2); if z≥1 it is
```
                  z(z+1)/2 + floor((B−z+1)/2).
```
In all cases the sum minus z is at least floor(B/2). For z≥1, subtracting z leaves z(z−1)/2 plus the floor, and each unit lost in the floor as z increases is paid by the triangular term. The tail therefore pays every earlier height under the ordered completeness test. Tail positions themselves are paid because above one the next height is at worst one less, and the final height is binary. If x>A+B+1, every fold translates and the final height is ≥2. Sharpness for A≥2 is the prefix [A] with 2A−3 tail ones: x=A+1 enters that tail at 1; its total is A−1, and the first height A+1 is not paid. This strengthens the universal tail criterion, although it leaves Euler's already exact numeric ceiling 65,611 at the actual anchor unchanged.

**Infinite fixed-wheel obstruction.** For the same fixed odd Q, begin in a unit class modulo Q with any finite tape of physical gaps 2Q and 4Q. Apply the wheel-compatible controller repeatedly to the whole enlarged prefix, restarting after each forced failure. It appends at least one and at most twice the current number of gaps, again using only 2Q and 4Q, so the failure depths go to infinity. The resulting increasing odd tape stays forever in a unit class of the fixed wheel, has the uniformly bounded normalized alphabet {Q−1,2Q−1}, and fails the binary condition infinitely often. This rules out a proof from a fixed finite wheel and a raw cap **alone**, not a proof exploiting actual mod-class transitions or growing-wheel statistics. It does not use Dickson; conditional prime realizations are separate finite translations, not this infinite tape.
