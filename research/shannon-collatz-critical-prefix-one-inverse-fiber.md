# A critical-density Collatz test using one representative per odd fiber

This supplements [Euler's adversarial prefix bound](https://github.com/eliottcassidy2000/math/blob/721f77b597adcfafbcc5e2adbaf2f7e91513a836/research/collatz-clock-readout-adversarial-prefix-errors.md). Its hypothesis is about the actual tape, not a random model or an assertion that every orbit meets it.

Let s_N count odd steps in the first N steps of the shortcut map, and D_N=N−s_N log₂3. If
```
    limsup_N [D_N − (3/32)log₂ N] = +∞,
```
no such positive orbit exists. In particular, nonrepeating trajectories and hence hypothetical divergent trajectories obey D_N≤(3/32)log₂ N+O(1). The comparison works even at limiting critical odd density, by controlling logarithmic excursions below it.

## Compress the carry by exact inverse fibers

Write U(m)=(3m+1)/2^v₂(3m+1) on odds. Odd inputs in the same U-fiber are precisely one chain under g(m)=4m+1: they have the same odd output, and their halving valuations have the same parity and differ by successive increments of two. Primitive starts of the chains are the odd integers not congruent to 5 mod 8. After the first odd step, no later odd input is divisible by three. On a nonrepeating orbit there is at most one input in each U-fiber, since two would have the same next odd state. This permits replacing each odd input by the smallest nonmultiple of three in its own fiber. The replacements are distinct and only increase the reciprocal sum.

The canonical set C consists of:
- primitive starts not divisible by three, density (3/8)(2/3)=1/4;
- g(m) for primitive starts divisible by three, density (3/8)(1/3)(1/4)=1/32.

The class description is periodic (one may use modulus 96); the density is exactly 9/32. Thus for any s distinct representatives their sum of reciprocals is at most (9/32) log s + O(1), by taking the s smallest members. This leading coefficient is optimal for this one-fiber relaxation: the canonical set itself has precisely one allowed representative per fiber. Counting all odd nonmultiples of three instead would give coefficient 1/3.

## Pay the inhomogeneous terms at critical density

For a nonrepeating shortcut orbit the exact log product is
```
    log₂ x_N = log₂ x_0 − D_N
              + Σ_(odd inputs m) log₂(1 + 1/(3m)).
```
Use log(1+z)≤z and the canonical-fiber estimate, allowing an O(1) contribution for a possible initial odd multiple of three. The carry contribution is at most (3/32)log₂ N+O(1). The claimed limsup would then force an integer state below 1, impossible. A periodic positive tail with odd steps has positive mean carry on its cycle; its cycle slope therefore gives D_N=−cN+O(1) for c>0. This includes the 1↔2 shortcut cycle. So the displayed sufficient condition actually cannot occur on an infinite tape at all, including that cycle's full tape. The useful stopping formulation is to impose it on prefixes before the first entry in a known finite target: for a candidate orbit never hitting that target, the same contradiction applies. This is a critical-prefix obstruction, not a theorem that real convergent tapes satisfy the asymptotic test.

The same proof gives a finite receipt whenever the odd inputs of the prefix are nonrepeating and after the first one lie outside 3ℤ. If its exact D_N beats log₂ x_0 plus the canonical harmonic upper sum divided by 3 log 2 (and the first odd-input correction), that prefix cannot exist. Repeated inputs certify a cycle, which still needs its separate cycle test. This pairs the signed-table carry with the three-adic inverse-fiber quotient from [Principia's frontier](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md); the canonical alternatives play the same role as one named partner per marked tournament bucket. The next improvement would use more than one layer of collisions, not assume independent occurrence of low-density prefixes.
