# The shared CRT wheel on the protection core

Continue the [protected-offset result](https://github.com/eliottcassidy2000/math/commit/d521ad2c5d9d04c297e821a1bd0b303c08d52765) for Erdős #141. The difference between making each gap removable and making **all protection-core** gaps removable in one chart is already visible at \(d=4\cdot2310\). This is a modulo-wheel result, not a proof that any of the eleven marks are prime.

## Exact reduction

Write \(d=2310s\), \(e=\operatorname{rad}_{>11}(s)\), \(c=s/e\). Use a wheel containing primes up to \(B\) and all prime factors of \(d\); require no mark \(n+jd\), \(j=0,\dots,10\), to be divisible by a wheel prime. The offsets that those factors of \(d\) cannot remove in *any* admissible base chart are precisely \(h=2310e\,t\). This is the protection core, not the full survivor set of a single chart: for example \(n\equiv1\pmod{2310}\) leaves \(h=12\) untouched by all five base primes at \(d=2310\). Restricting the calculation to the protection core, the candidate set is
\[
 U_c=\{1\le t<10c:t\not\equiv0\pmod c\}.
\]
For each prime \(13\le p\le B\) not dividing \(s\), choose one residue \(x_p\) other than \(0,c,\dots,10c\bmod p\), and cover all candidates \(t\equiv x_p\bmod p\). Each allowed choice corresponds to \(n\equiv-(2310e)x_p\bmod p\), and the choices combine by CRT. Active \(p\ge10c\) can each cover any one remaining \(t\) and cannot cover two: all \(t\) and all marked coordinates are distinct as residues. They are literal interchangeable singleton resources.

The exact search uses only the smaller primes as named choices. Take an uncovered \(t\) with fewest still-available named choices. In any completion, some unused named prime covers \(t\) in its unique class, or a singleton prime covers it. Branch over those possibilities. Reject a state if the separate maximum capacities of all unused primes sum to less than the remaining demand. No tuple of individual cover tests is substituted for the shared chart.

## Small sharp cutoffs

| \(s\) | First bank with enough separate capacity | First bank covering the entire core |
|---:|---:|---:|
| 2 | 47 | 47 |
| 3 | 73 | 73 |
| 4 | 101 | 103 |
| 5 | 113 | 127 |
| 6 | 151 | 157 |
| 7 | 179 | 179 |

For \(s=4,B=101\), every gap is individually removable (choose its own residue at a prime greater than \(40\)), and total separate capacity is 30, exactly the demand. Yet no allowed chart covers all gaps. The large primes must be allocated without overlaps between the useful smaller-prime classes, and their individual capacities cannot enforce that.

## Greedy construction in a linear-size prime bank

For \(11\)-smooth \(s\), a shared assignment always exists with wheel cutoff \(B=O(s)\). This improves the \(O(s\log s)\) cutoff obtained by using a new prime for every gap. The greedy argument also gives a useful explicit bound when some primes of the bank divide \(s\).

Set \(X=10c\). For each active prime \(13\le p\le z\), greedily choose the allowed class currently containing the largest number of survivors. At most \(11\lceil X/p\rceil\) surviving candidates are in disallowed classes, so the decrease is at least \((U-11\lceil X/p\rceil)/p\), even when the expression is negative. Thus the residual satisfies a recurrence with multiplier \(1-1/p\) and additive error \(O(X/p^2+1/p)\).

Let \(P(z)=\prod_{13\le p\le z,\ p\nmid s}(1-1/p)\). Divide the recurrence by the partial product at each step. That product is at least a constant multiple of \(1/\log p\) by Mertens' product estimate (skipping primes only increases it). The resulting error sum is bounded by \(O(X\sum_{p}(\log p)/p^2+\sum_{p\le z}(\log p)/p)=O(X+\log^2 z)\); the latter estimate even follows by summing over all integers. In particular with \(z\le X\), the residual is \(O(XP(z))\). At \(z=X\) and \(11\)-smooth \(s\), this is \(O(X/\log X)\), and the prime number theorem supplies enough singleton primes in \((X,AX]\) for a fixed absolute \(A\). Assign them injectively to the survivors and use CRT. None can hit a marked coordinate.

This gives a constructive finite sieve witness for every smooth difference, even at heights where pointwise tests are a poor guide. The output \(n\) is a congruence class in which the unmarked offsets **inside the core** are composite for sufficiently large \(n\); it makes no unconditional assertion about finding a progression of eleven primes in that output class.
