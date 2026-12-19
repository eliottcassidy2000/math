# The 164-gap cap-twelve ceiling is sharp at the level of admissibility

The [normalized wheel bound](https://github.com/eliottcassidy2000/math/blob/ec977d6167f6b2eb034eeda5725d57628e0c2471/research/gauss-gilbreath-cap-twelve-raw-window-61-wheel-bound.md) rules out 166 points at cap 12. Its 32 surviving normalized runs of 165 points all remain feasible through prime 163. **All 32 are admissible to every prime**, since a list of 165 points cannot occupy every class modulo a prime larger than 165. Thus 164 is the exact raw cap-twelve ceiling conditional on Dickson, not just a bound that a larger finite prime wheel could lower.

Run the same replay with the prime list extended by 67,71,73,79,83,89,97,101,103,107,109,113,127,131,137,139,149,151,157,163. At every one of these steps it retains 32 normalized runs, all of length 165. No new normalized run of that length can be created on these steps because each preceding candidate already has exactly 165 points: any deletion would push it below the cutoff. All 32 therefore survive individually. Above 165 a phase that deletes none exists automatically.

To turn an admissible run into *consecutive* primes conditional on the linear prime-tuple conjecture, name all unmarked integer offsets between its endpoints. Choose a distinct prime exceeding the span for each and fix the translation by CRT to make that offset divisible by its assigned prime. None of these choices forbids a marked position because the assigned primes exceed the span. The marked forms remain admissible at all other primes, so Dickson supplies arbitrarily large starts where all marks are prime, while the intervening unmarked values are composite. No actual prime run of length 165 is claimed.

## Replay patch

In the linked wheel code replace its extension list with
~~~js
[29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131,137,139,149,151,157,163]
~~~
and its final assertion with
~~~js
if(stats.at(-1)[0]!==163 || stats.filter(([p,n,l])=>p>=61 && (n!==32 || l!==165)).length)
  throw Error(JSON.stringify(stats));
~~~
The exact replay was also run through prime 199, beyond the number of marked positions. This is a raw-window extremum, separate from the depth at which the difference triangle becomes binary.
