# Nine actual 6/12 collar steps through ten billion

The [one-billion pass](https://github.com/eliottcassidy2000/math/blob/4dcfd4941d9ed908cc78e5f0d1c459970a076737/research/gilbreath-actual-six-twelve-collar-eight-through-billion.md) is extended with the same segmented proof through 10,000,000,000. **Exactly one** actual collar in that range has nine steps after its leading four, and none has ten. The word is `221222122`, in units of six after the initial gap four, with consecutive prime endpoints
```
9391755463, 9391755467, 9391755479, 9391755491, 9391755497, 9391755509, 9391755521, 9391755533, 9391755539, 9391755551, 9391755563
```
The counts of prefixes of lengths one through nine are `5600064,866646,124739,19716,2697,343,60,5,1`. In particular the global actual-prime lower bound is nine, compared with the [global endpoint wheel upper bound of thirteen](https://github.com/eliottcassidy2000/math/blob/812fee980682dc303ddcf37a5174c497b3775bbe/research/gilbreath-six-twelve-collar-wheel-5-7-11-cutoff.md). This is not an all-prime upper bound of nine.

The positive witness can be checked by trial division of the eleven endpoints through their square roots. For each omitted odd integer, the following (offset from 9391755463, proper divisor) pair supplies a direct certificate:
```
2:3  6:26993  8:3  10:29  12:5  14:3  18:601  20:3  22:5  24:41  26:3  30:443  32:3  36:7  38:3  40:13  42:5  44:3  48:263  50:3  52:5  54:43  56:3  60:59  62:3  64:7  66:13  68:3  72:5  74:3  78:7  80:3  82:5  84:37  86:3  90:17  92:3  94:229  96:991  98:3
```
To reproduce the full scan, compile the linked one-billion sieve and use the argument `10000000000`; retain the 64-bit products `1LL*p*p` in the base-prime loop and its inner-sieve guard. Prime gap and initial run state continue across segment boundaries.
