# The observed spacing pins the old Gilbreath pair to a single translate

The [relative-shift test for the extended pair](https://github.com/eliottcassidy2000/math/blob/387a37f9bb93c6764b15b6e17c08c410c1814349/research/gilbreath-hard-pair-probe-lifetime-and-relative-shift.md) can be strengthened at the original separation 44,246: there is **only one** positive translate on which even the old pair has all its selected sites prime. On that unique translate the two next consecutive half-gaps differ. So there is no shared literal consecutive-prime probe of even length one at this spacing, at any cap.

The two old actual-offset sets are A={0,2,6,8,12,18,20} and B={0,6,10,12,16,22,24}. Modulo 11 the union A ∪ (44246+B) covers every residue. If all selected sites are prime after translating by t, some selected site must therefore equal 11. The only possible t≥2 are 11,9,5,3, since the second interval starts beyond 11 and only the first four A-positions lie at most 9. The values 9 and 3 yield a selected 9, and t=5 yields a selected 25. At t=11 the two consecutive-prime windows are

    11,13,17,19,23,29,31
    44257,44263,44267,44269,44273,44279,44281.

The next primes are 37 and 44293, respectively, so the first literal continuations are half-gaps 3 and 6. Trial division through the square root of each integer in the intervals gives the following complete check:

```js
function prime(x){if(x<2)return false;for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true;}
const S=[0,2,6,8,12,18,20,44246,44252,44256,44258,44262,44268,44270];
if(new Set(S.map(x=>x%11)).size!==11)throw Error("wheel");
const candidates=S.map(x=>11-x).filter(x=>x>=2);
if(String(candidates.filter(t=>S.every(x=>prime(t+x))))!=="11")throw Error("pin");
const P=(a,b)=>Array.from({length:b-a+1},(_,i)=>a+i).filter(prime);
if(String(P(11,37))!=="11,13,17,19,23,29,31,37"||
   String(P(44257,44293))!=="44257,44263,44267,44269,44273,44279,44281,44293")
 throw Error("next");
```

Thus this observed spacing is special for the opposite reason from an admissible extrapolation: it is a finite exceptional realization pinned by a small prime, not the first sample of a movable prime pattern. The result does not exclude literal shared extensions at other spacings.
