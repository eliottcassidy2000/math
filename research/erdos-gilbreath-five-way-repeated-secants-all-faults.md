# Repeated integer secants have exact fault cost 3t+2

The [five-way interval dictionary](https://github.com/eliottcassidy2000/math/blob/aa9bb465cf6d3cc246aa0cd4c1328152f41bfb24/research/shannon-gilbreath-five-way-secants-exact-fault-frontier.md) and the [Boolean Fano feedback law](https://github.com/eliottcassidy2000/math/blob/9778442fae39b2f6d2a8b19971629960756fc84b/research/euclid-gilbreath-five-way-all-t-adaptive-fano-budget.md) have different sharp answers when repeats of **full-valued** intervals are allowed. With independently faulty reports and at most t lies, both fixed and adaptive worst-case budgets are exactly **3t+2**. On the full seven-Boolean-query menu the adaptive budget is 3t+3. This result does not assume an extra XOR oracle or permanent endpoint errors.

## Fixed distance, including even targets

For required minimum answer distance d>=1, the exact number of fixed (possibly repeated) full interval reads is **ceil(3d/2)**.

Use the two ternary intervals (1,3) and (0,7) and the four-valued chord (1,7), with the endpoints indexed as in Shannon's note. In source tape order their answer partitions are:
```
(1,3): {0,1} {2} {3,4}
(0,7): {0,3} {1,4} {2}
(1,7): {0,4} {1} {2} {3}
```
No pair belongs to the same class in two of these partitions, since any two partitions alone distinguish all five tapes. Repeat the intervals floor(d/2), ceil(d/2), ceil(d/2) times, in any order. Then even the two smallest multiplicities add to d.

For the lower bound keep three ordinary paths containing the chord's doubled pair, for example 0,1,4. Every available interval, not just these three, is at most binary on that triple: the unique four-valued chord merges 0 and 4; the ternary intervals are binary on all ordinary paths, and the other types are already binary. A query distinguishes at most two of the three pairs. Summing the three distance demands gives the bound.

## Adaptive upper and lower at all t

The same three-path restriction gives the feedback lower bound. Answer by the majority of the three while all survive, spending at most one allowance per query. At the first elimination, after k queries, the eliminated tape has spent t+1 allowances; the other two retain combined allowance at least 3t+1-k. Two live hypotheses with allowances a,b require at least a+b+1 further queries: on a separating question the adversary may spend one allowance, and a nonseparating question costs no allowance. Thus the total is at least 3t+2. If no tape is eliminated earlier the protocol cannot have succeeded.

For a direct adaptive upper bound, repeat the four-valued chord while at least three candidates remain. With remaining allowances a_1>=a_2>=a_3>=0, use the potential a_1+a_2+a_3+2. Each chord answer leaves at most two candidates' allowances unchanged. If three candidates survive the sum of their top three allowances drops by at least one. When only two survive, switch to any interval separating them and use a+b+1, which is at most the previous potential minus one. The initial potential is 3t+2. Reports outside all live answer classes only decrease more allowances. Under honest answers, this particular strategy takes t+1 on each of the three singleton chord classes and 2t+2 on the two members of the double class; its uniform honest mean is 7(t+1)/5, not claimed universally optimal.

This concerns the same finite prime-wheel tape dictionary. It makes no claim about primality or the existence of the assumed read channel on actual prime data.
