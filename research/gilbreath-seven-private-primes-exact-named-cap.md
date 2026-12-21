# Sharp prime cap for independent seven-switch CRT control

The [optional-hole prime caps](https://github.com/eliottcassidy2000/math/blob/a08dfc9ed03283c8b89d596fd485fcc09b88be7e/research/gilbreath-optional-guard-prime-cap-frontier.md) allow every word its own guards. The [shared-background construction](https://github.com/eliottcassidy2000/math/blob/6b7941aa79c9b2fd8015bcce782e7843a7617aae/research/gilbreath-seven-crt-switches-shared-background.md) instead reserves one binary prime per switch. The latter model has the following exact caps for the private primes alone:

| Gaps | Minimum cap | Private primes in switch order 0–6 |
| --- | ---: | --- |
| (54,156) | 67 | 31,37,23,43,67,59,47 |
| (78,132) | 47 | 31,29,37,17,47,41,43 |
| (1152,1158) | 53 | 31,41,29,23,43,47,53 |

For a private prime to serve switch i, the two residues of that switch's sites must each be unique among the 23 possible marks. This is sufficient since the prime can kill the site not selected. It is necessary: each of the other switches can independently pick either of its sites while i is held fixed, and the phase at this prime may only depend on i. The two sites of i themselves must also have distinct residues. Thus the dictionary is a matching between the seven switch names and eligible private primes, with both local residues checked. Under each stated cap, the listed assignment works. Strictly below it only six primes are eligible for even one switch, which proves necessity without a matching solver.

```python
from math import isqrt
for S,a,cap,assigned in [
 (105,27,67,[31,37,23,43,67,59,47]),
 (105,39,47,[31,29,37,17,47,41,43]),
 (1155,576,53,[31,41,29,23,43,47,53])]:
    P=[p for p in range(3,cap+1,2) if all(p%d for d in range(2,isqrt(p)+1))]
    E=[(j*S+a,(j+1)*S-a) for j in range(7)]
    U={*(j*S for j in range(8)),7*S+a,*(x for pair in E for x in pair)}
    eligible={p:{j for j,pair in enumerate(E)
                 if all(sum(y%p==x%p for y in U)==1 for x in pair)} for p in P}
    assert {p for p in P if eligible[p]}==set(assigned)
    assert max(assigned)==cap and len(set(assigned))==7
    assert all(j in eligible[p] for j,p in enumerate(assigned))
```

The unrestricted parity matching, wordwise cap, and reversible named-switch cap are genuinely different. In particular the longest palette needs prime 2311 to attain the unrestricted minimum budget for some words, but only 53 for a reversible seven-prime bank if one allows one private guard per switch. No constraint on the many common background primes is claimed here; the simultaneous prime realization also remains conditional.
