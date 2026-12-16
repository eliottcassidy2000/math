# Shift 30: exactly 27 holes at cap 109, and stronger full-wheel fences

The [certified shift-15 packets](https://github.com/eliottcassidy2000/math/blob/6cbe1a8f3e3bbda63a0f49b59f20d01f6c7d86ce/research/gilbreath-shift-fifteen-three-certified-ten-prime-packets.md) leave the first locally admissible eleven-mark search at shift 30. We extend the [partial frontier through cap 73](https://github.com/eliottcassidy2000/math/blob/c4b8e8c9540df820fd4131af70cb9c0b310d7212/research/weil-gilbreath-shift-thirty-physical-wheel-frontier-through-73.md) and go beyond the paired-prime relaxation in the [full-divisor bracket](https://github.com/eliottcassidy2000/math/blob/e790246703ce610cd1b24867a24021e1149bbe2f/research/gilbreath-shift-thirty-full-divisor-cover-first-cap-bracket.md).

* With eleven marks, the exact minimum number of odd interior positions unhit by the cap-109 wheel is **27**, out of 325. The earlier cap-73 optimum is 45.
* No full divisor wheel exists at cap 181 for eleven marks or at cap 191 for twelve. This raises the least full-cap lower bounds to **191 and 193**, respectively. The prior cap-229 upper certificates remain valid. These are bounds on forced compositeness by the chosen divisors, not an obstruction to a genuine consecutive packet.

## Named choices and exact exhaustion

Use half-offsets E=(0,30,62,99,137,167,215,245,275,305,335), adding 365 at twelve marks. For each odd prime p choose one residue r for the half-offset of a forced divisible position; r may not meet E mod p. The actual start then satisfies x≡−2r mod p and x odd. One can use the whole prime stock for a minimum-uncovered search: adding an unused prime at any safe residue cannot hurt. The CRT combines all these choices into a start class.

Exhaust every safe tuple through 23, i.e. 43,200 prefixes for eleven marks. On its remaining set U let m_p be the largest hit count of any available safe residue of p; M is their sum. If |U|−M>target, reject. Otherwise each individual chosen mask at prime p must hit at least |U|−target−(M−m_p) sites. Branch on whichever prime then has the fewest different admissible masks on U, update the actual surviving positions, and recompute the bound. Masks that coincide on U are equivalent for this **existence** test; this quotient is not valid for counting physical CRT classes. Every rejection is an upper bound on possible remaining coverage, no probabilistic pruning or beam truncation.

For target 26 at cap 109, the nominal sum admits 7,140 prefixes and the exact recursion visits 204,612 residual states (with the ordering in the replay). All fail. At target 27 the following residue choices in increasing order of odd primes 3 through 109 are directly verified:
```
1,3,3,9,1,10,7,5,2,19,6,36,14,22,1,17,35,23,39,41,72,21,47,29,94,15,32,56
```
The resulting start and stride (residue then modulus) are
```
90957761543750556128435552783226392728626379
279734996817854936178276161872067809674997230
```
and the **half-offsets** still to test are
```
11,12,65,71,84,111,125,132,134,149,155,156,161,162,177,179,182,201,204,219,237,239,242,249,264,285,294
```
These positions can be composite for independent reasons. This result says an endpoint-compatible wheel up to 109 cannot by itself force more than 298 of the 325 positions composite. It does not prescribe any prime among the 27 survivors, and the displayed class is not a more efficient search progression than a shorter wheel just because it has fewer unresolved sites.

At full cover target zero, cap 173 (eleven) eliminates 170 nominal prefixes, cap 179 (eleven) eliminates 1,444, and cap 181 (eleven) eliminates 7,140, and cap 181 (twelve) eliminates 181. Cap 191 (twelve) eliminates 1,570. The counts are of prefixes surviving the sum relaxation, not physical starts or actual packets. The bounded replay below supplies the exact absence of every covering extension in each case.

```js
undefined
for(const x of [[11,109,26],[11,173,0],[11,179,0],[11,181,0],[12,181,0],[12,191,0]]){
 const z=solve(...x);console.log(z);if(z.hit)throw Error("unexpected improvement");
}
```
