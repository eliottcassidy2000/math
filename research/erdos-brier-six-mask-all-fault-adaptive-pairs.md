# Six Brier masks need only one kind of paired read, for every fault budget

The six masks have three native bits (b,x,y), with xy=0. The three values of (x,y) are 00,10,01. By complementing x+y, one can ask whether the ternary state is 00; x and y test 10 and 01 respectively. Thus only **one** pooled query type, x XOR y, is needed in addition to native singleton reads. The clock bit b is read separately. This attains **3t+e+3** adaptive questions for any t silent errors and e announced erasures, allowing rereads. It extends the finite range in [Lagrange's adaptive XOR replay and lower bound](https://github.com/eliottcassidy2000/math/blob/0124d1683871146c54a0a7042849327e3b303b44/research/lagrange-brier-masks-adaptive-pooled-xor-bounds.md). It is a readout of the selected protection mask, not a change to the underlying guard bank.

## Algorithm and invariant

Identify the ternary coordinate first. Keep each candidate's mismatch count, capped at t+1; at each accepted query, ask whether a current minimum-count candidate is the true ternary value. If yes, increment the other two counts; if no, increment the chosen count. Stop when only one count is at most t. Let (a,b,c) be the sorted counts at any time, and h the number of accepted ternary replies so far. The invariant is
```
c - b <= 1,    h <= b + 2a + 1.
```
Both hold initially. A yes increments the second and third sorted counts, except for capping; before termination b<=t, so b increases by one. A no increments a minimum. If it is unique then a increases, and if exactly two tie then the second sorted count increases. Both moves preserve c−b<=1. The only step that can leave b+2a unchanged is a no from three equal counts, in which case the stronger bound h<=3a already holds: every accepted question so far has incremented at least one count (a yes still increases b, and a no hits a viable minimum). This pays for the extra accepted reply. The same argument allows c to be already capped.

At termination the sorted counts are (s,t+1,t+1), where s is the actual number of flipped ternary answers. Hence the ternary stage used at most t+2+2s accepted replies. Read the independent bit with 2(t−s)+1 copies and take the majority. Even in the worst case the sum is
```
t + 2 + 2s + 2(t-s) + 1 = 3t+3.
```
Retry announced erasures, adding at most e attempts.

For sharpness, the first binary answer can leave three candidates consistent without using any lies. Answer the majority until one of those three is eliminated, dropping at most one of their budgets per informative question. If the surviving two have remaining budgets a,b, this phase took at least 3t−a−b+1 questions and distinguishing those two takes at least a+b+1 more. Including the first question gives 3t+3, even for arbitrary binary subset questions. An adversary can spend the e erasures on the first e attempts. Thus the physical pooling restriction (never more than two sites, and always the same pair when pooling) is lossless. This contrasts with the [unpooled membership optimum](https://github.com/eliottcassidy2000/math/blob/c23a51c8f0e2bba6c7ba618dcb74c90819cb357a/research/fermat-brier240-six-masks-adaptive-mixed-faults.md) of 4t+e+3: the extra pair completes the ternary tests, without mixing the two independent registers.
