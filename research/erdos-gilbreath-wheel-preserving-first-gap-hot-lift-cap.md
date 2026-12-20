# Sharp wheel-preserving one-gap cap for every full Euler tape

[Weil's cap-four lift](https://github.com/eliottcassidy2000/math/blob/ff6981d3de741db6e44f40286f84834d71ffc193/research/weil-gilbreath-cap-four-universal-euler-hot-lift.md) changes only the first half-gap while retaining the full ordered Euler tape. A related [cap-31 swap](gilbreath-euler-cap31-wheel-and-endpoint-swap.md) fixes the endpoints for a particular core. Here one first-gap edit works for **every** full eight-lane Euler tape and any wheel modulus M, with all named residues preserved, but the total span is allowed to change.

Let D=lcm(2,M/gcd(M,2)), the smallest positive even half-gap edit preserving all residues when the starting integer stays fixed. The exact minimal admissible cap for a cold/hot pair of positive integer lifts differing only at the first half-gap is

```
first half-gap parity       D=2        D≥4
odd                          4         D+1
even                         4         D+2
```

For M=60, this gives exact caps **31** and **32**. The constructions below end hot at **28** and **30**, respectively, in half-gap units. The cold partner ends at zero. These are synthetic lifted windows, not new consecutive primes.

## Proof

Full coverage forces even apex: mod 2 the order-38 Pascal row selects half-gap indices 0,2,4,6,32,34,36,38 (from `38=32+4+2`). Each selected half-gap parity is the XOR of its two neighboring residue bits. The sum is exactly the parity of the eight-lane endpoint mask. The two values of the terminal bit each occur 16 times among the 32 full labels, so that parity is zero. No choice of integer lifts changes it.

First use ℓ=D+1 (odd) and choose positive half-gaps 1 at odd sites and D+2=1+ℓ at even sites. The cold lift is divisible by ℓ from its first difference row onward, with maximum at most ℓ, so its even apex is zero. Change the first entry by D, from 1 to D+1 if odd or from D+2 to 2 if even. Every named label is unchanged. In the first difference row the leftmost value is either 1 or D, since its immediate neighbor is an unchanged entry from {1,D+2}. All columns to its right are unchanged and from then on contain only 0 or ℓ. Thus the leftmost value stays in {1,D}; the even apex must be D. This gives cap D+2 for either parity.

If D≥4 and the first entry is odd, improve the cap by choosing ℓ=D−1 instead: odd entries 1, even entries D. Change the first entry from 1 to D+1. The cold apex is again zero. The first leftmost difference is either D or 1. The suffix differences are 0 or ℓ, and at least one of its leftmost differences is ℓ: the suffix input is nonconstant, since a constant half-gap parity suffix would make its residue signs constant or alternating and repeat a label. For a binary string which is not constant, the first prefix that differs from its initial constant run has a nonzero absolute-difference apex (that new endpoint has coefficient one in the Pascal row). At the first ℓ fold the left boundary is in {1,ℓ−1} thereafter. The even apex is ℓ−1=D−2≥2.

Both edits shift every later cumulative position by ±2D and preserve parity of the modified half-gap, so they preserve the wheel residues and the entire ordered Euler tape. Positivity and a nonzero multiple of D give the lower bounds 1+D and 2+D for odd and even initial entries. When D=2 and the initial entry is odd, [the cap-three theorem](erdos-gilbreath-cap-three-alternating-run-cooling.md) forbids a hot full-tour lift and the cap-four construction attains the bound. If any row had ever been binary it could not subsequently have a hot apex, so all the attained positive even apices certify no cooling along the chosen triangle.
