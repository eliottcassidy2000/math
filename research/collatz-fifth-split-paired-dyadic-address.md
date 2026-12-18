# Collatz fifth split: a shared dyadic address for both descent probes

Continuation of [the target-adjacency residue](https://github.com/eliottcassidy2000/math/blob/7b88f8442eead3545591de1bbe2d614730cb1bc5/research/collatz-0110-split-target-adjacency-one-residue.md) and Shannon's two progression witnesses. Here the target-adjacent minimum-width 0110 split is only a necessary local pattern, not assumed realizable.

Put m=25339+24576t (t a nonnegative integer) and p=2m−5461. Both are named odd sites in the putative cycle, and m is its least odd site. Use the shortcut map T(z)=z/2 for even z and (3z+1)/2 for odd z. On this whole family the targets reached from p and m in two and one shortcut steps, respectively, are x=33913+36864t and y=x+4096. Both then follow the same twelve-letter shortcut word 101101110101. The two landing sites are

    U(t)=54326+59049t,   V(t)=60887+59049t.

Thus V(t)=U(t+1/9) over the 2-adics, since the separation 6561=3^8 is one ninth of the slope 59049=3^10. At every finite binary precision the second probe is exactly the first parity chart at the address translated by 9^−1. The height comparison still uses the *original* m(t), not the boundary translated with the chart. A shortcut landing below m is impossible in the cycle even if landing is even: its next odd site is no larger.

## The complete first split

Take t=r+8s. These continuation words start at U or V, after the common word.

| r | Site | Word | Landing |
|---:|:---:|:---:|---:|
| 1 | V | 00 | 29984+118098s |
| 2 | U | 00 | 43106+118098s |
| 3 | V | 010 | 89263+177147s |
| 4 | U | 010 | 108946+177147s |
| 5 | V | 00 | 89033+118098s |
| 6 | U | 00 | 102155+118098s |
| 7 | U | 100 | 175376+177147s |

In all cases the constant is below 25339+24576r and the slope is below 196608. Thus t=0 mod 8 is the only surviving class at this split. The r=1,2,3,4,7 exclusions extend the two supplied progression witnesses r=5,6.

## Exact deeper census

For t=r+2^L s, evolve each (b,c) with b+cs the current landing. While c is even, a=b mod 2 and the exact update is ((3^a b+a)/2,3^a c/2). Read each landing in the original height frame. When c is odd, another physical bit is needed. The [replay](./collatz_fifth_split_paired_probe.mjs) checks constant and slope, and also counts finite stragglers on classes where only the tail can be excluded. None appeared at the listed depths.

| L | Neither rules out | Only U rules out | Only V rules out | Both rule out |
|---:|---:|---:|---:|---:|
| 3 | 1 | 3 | 3 | 1 |
| 9 | 22 | 120 | 120 | 250 |
| 12 | 110 | 680 | 680 | 2626 |
| 15 | 484 | 4010 | 4010 | 24264 |
| 19 | 3762 | 45418 | 45418 | 429690 |

At L=19 the two-probe test leaves 3762/524288 = 0.7175% (rounded); either probe alone leaves 49180/524288. The least surviving residue is 136, giving first unexcluded base 3,367,675 for this test. A survivor is not a cycle witness, and these counts concern uniform affine descent only.

## Why this certificate family eventually has density zero

U(t) has odd slope, so initial shortcut-parity words of length L occur once each among t mod 2^L. This follows inductively: across the two lifts of a residue, the next state changes by an odd multiple of the new parameter bit. For a word of L steps with j odd moves the slope relative to the marked minimum is (59049/24576)·3^j/2^L. Fix any alpha strictly between 1/2 and log_3(2). For sufficiently large L, j<=alpha L forces that ratio below one, hence a descent for all sufficiently large t in its cylinder. The remaining proportion is at most the fair binomial upper tail, bounded by exp(−L D(alpha || 1/2)). For each fixed L the omitted small-t exceptions of the excluded cylinders are finite and do not affect upper natural density. Letting L grow gives density zero for bases not ruled out by such certificates. This does not replace a uniform argument eliminating every individual base.
