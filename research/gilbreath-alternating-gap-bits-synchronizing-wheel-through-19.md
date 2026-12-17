# Alternating half-gap bits: a synchronizing wheel through 19

For any increasing sequence of primes above 19, if the half-gap parities alternate for 2n gaps, its span S satisfies the exact wheel bound
```
164707 S >= 3233230 n - 668347184.
```
The slope is about 19.63019 per pair, versus the [mod-210 slope of 14](https://github.com/eliottcassidy2000/abstract-structures/blob/805ddd5289f715873cefce4a222dfaa2b1826c4b/concepts/exact-vs-noisy-traces/alternating-half-gap-wheel-210-and-heawood-fault-budget.md). Neither endpoint nor consecutiveness is assumed among the primes. Slope and intercept are sharp for the wheel only. No Gilbreath assertion for arbitrary parity histories follows.

## Greedy reduction and synchronization

Let W be the primorial and retain the odd integers coprime to W. For the gap pattern 2,0,2,0 modulo 4, start at a retained x and always choose the earliest allowed next site of the required mod-4 class. Every competing path starting at x must visit the same mod-4 class at each index, so by induction the greedy endpoint is at most its endpoint. The opposite gap phase has the same sharp wheel bound by reversing and negating an entire path, preserving all the allowed residues.

The required classes of successive endpoints follow the two-symbol cyclic word 0011 up to phase (0 denotes 1 mod 4; 1 denotes 3 mod 4). View the scan as a four-state machine: advance the phase iff the retained site's bit matches the bit currently requested. Any contiguous 0011 in the retained stream resets every phase to the same state. Such a block exists for every primorial through P >= 5. Choose x = 1 mod 4, x = 1 mod 3, and require x,x+4,x+6,x+10 to avoid zero at every prime dividing W. This is possible by CRT: modulo 5 there are two choices, and for larger primes at most four residues are excluded. The only other odd sites, x+2 and x+8, are divisible by 3. The period 2W in the integer coordinate always preserves both the arithmetic mask and the mod-4 reading. It follows that after a reset every further wheel period carries exactly the same greedy trace. In particular the pair-return residue map has a unique recurrent cycle and makes one wheel turn per cycle. To see uniqueness on pair boundaries, fix the absolute phase of the requested word, determine the trace after a reset, and retain just the matched endpoints after which the next gap is 2 mod 4. This selects exactly the pair-boundary states. For either starting residue mod 4, a full cycle visits both pair orientations, so shifting the absolute encoding by two exchanges those orientations without changing the pair-boundary residue set.

## Exact finite audit

Compute a successor map on retained indices i in 0..W−1, with x=2i+1. For each i, let a(i) be the least positive step to a retained index of opposite parity, and b(i) the least positive step to a retained index of the same parity. Both arrays come from a single backward scan over two wheel periods, keeping the next retained index of each parity. Put
```
D(i) = a(i) + b((i+a(i)) mod W)
F(i) = (i+D(i)) mod W.
```
If the cycle has L pair steps, its mean span per pair is M/N = 2W/L reduced. Set r(i)=M−2ND(i). The accumulated cycle reward is zero. For a cycle state set H(i) to the maximum prefix reward over at most one circuit, including the empty prefix. Off the cycle evaluate H(i)=max(0,r(i)+H(F(i))) backwards from the cycle. A sliding maximum of doubled cumulative cycle rewards computes all cycle H in linear time. These give a certificate independent of a shortest-path solver: check H>=0 and H(i)>=r(i)+H(F(i)) for every retained i, and telescope. The reported intercept is max H/N. Every finite H maximum is attained by definition; the table also records explicit attaining starting sites and lengths.

| Last wheel prime | Retained states | L | M/N | max H/N | Start | Pairs |
|---:|---:|---:|---:|---:|---:|---:|
| 7 | 96 | 30 | 14 | 24 | 11 | 6 |
| 11 | 960 | 314 | 2310/157 | 15192/157 | 1607 | 102 |
| 13 | 11520 | 3578 | 30030/1789 | 644860/1789 | 10937 | 507 |
| 17 | 184320 | 55774 | 510510/27887 | 21441876/27887 | 40877 | 23464 |
| 19 | 3317760 | 988242 | 3233230/164707 | 668347184/164707 | 625103 | 430640 |

The final witness ends at 9,074,591 and spans 8,449,488. Repeating the cycle rules out any larger slope with a fixed intercept. For actual primes these are lower bounds only: the arithmetic wheel certifies no primality or missing primes between entries.

The structural gain is the reset, not the larger modulus by itself. A general prescribed half-gap tape still admits the greedy reduction, but a finite reset for the periodic matcher needs a separate proof for that tape. Even an exact parity reset does not reset the integer differences in the Gilbreath array.
