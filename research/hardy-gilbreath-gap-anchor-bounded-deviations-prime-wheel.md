# Sharp prime-gap limits when an anchor has only a few deviations

The [wheel for full-range Gilbreath resets](https://github.com/eliottcassidy2000/math/blob/9640fa03befc082cbee839d2ea11d9bf090a7d02/research/hardy-gilbreath-full-range-reset-prime-wheel.md) prices a long constant anchor followed by labeled pulses. The following is a robust wheel statement for any consecutive prime-gap word over two gap sizes, with no full-range assumption. All primes in the word must exceed the wheel primes being used.

## One wheel prime: exact repair budget

Suppose the usual full gap is A, an exceptional full gap is B, and a run uses at most r exceptional gaps. At prime p with p∤A, rescale the prime residues by A^(-1). The usual step is +1 and the exceptional step is h=B/A mod p, represented in {0,…,p−1}. The maximum possible length in gaps of a walk avoiding residue zero is exactly
```
p−2 + r·L_p(h),
L_p(0)=1,    L_p(1)=0,    L_p(h)=p−h+1 for 2≤h<p.
```
Work in the ordinary ordered representatives 1,…,p−1. Every usual step raises the representative by one and never wraps (it would land at zero). An exceptional step can lower it by at most p−h when h≥2, so a walk of length n with e exceptions has net displacement at least n−e(p−h+1) and at most p−2. When h=0 the exceptional step stays put; when h=1 it does the same thing as a usual step. Sharpness for h≥2 is the greedy path: begin at 1, walk to p−1, jump to h−1, then walk back to p−1. That loop costs one exceptional gap and returns in p−h+1 steps. The other cases are immediate.

For p|A but p∤B, the roles are different: **there can be at most p−2 exceptional gaps in the entire run**, no matter how many anchor gaps separate them. Only exceptional gaps change that prime's residue, and p−1 such changes starting from any residue would exhaust all residues. Thus one prime can cap the supply of exceptional steps while another prices how far each such step can get. If p divides both sizes this prime gives no restriction.

## Four sharp bounds for actual consecutive primes

Take A=6. Above 5, the 3-wheel permits at most one gap B when 3∤B. The 5-wheel prices that one jump with h=B mod 5. It follows that the following are **global** ceilings, attained by actual consecutive-prime words:
```
B     max number of gaps      one attaining prime interval
2             7                 344231–344269
4             5                 151–179
8             6                 226631–226669
10            4                 241–269
```
For example the 6-or-8 word above 5 cannot reach seven gaps: the 5-wheel needs two gaps of size 8, while the 3-wheel allows only one. The attaining pattern is (6,6,6,8,6,6). The 6-or-2 word (6,6,6,2,6,6,6) is also the complete depth-3 full-range reset from the previous note. The wheel calculation now proves its seven-gap length is globally maximal for that pair, without needing the word to be a reset.

For a larger named exceptional alphabet at one prime with p∤A, take the largest L_p among its permitted residues: the same telescoping upper bound applies and a single best exceptional symbol attains it locally. Across primes the local best symbols need not coincide. This separates local marked address constraints from a single compatible global choice, much like the shared-sign seam in the [modular multiplication atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md). It does not reduce all near-range offsets to one exceptional alphabet or settle the leading wall.

Replay: directly traversed the residue graph with exception counts 0,…,12 for every h at every prime up to 61 (6,513 cases), verifying the exact longest path above. A sieve through five million independently reproduced the attaining sequences in the table. The existence of those sequences was finite verification; their upper bounds are unconditional for runs above 5.
