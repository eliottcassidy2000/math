# The sharp two-read feedback gain for any asymmetric star

The [reflected-family optimum](https://github.com/eliottcassidy2000/math/blob/6d226aa314d2c752885169d2ef37c149d03fe94c/research/cauchy-broadcast-asymmetric-two-read-feedback.md) is the global optimum over all fair-root, conditionally independent binary stars, with any number of leaves: the gain in Bayes success from two adaptive rather than two fixed reads is at most **(3−2√2)/2**. Strictly positive channels approach the bound and the boundary example attains it. No claim is made about dependent leaves.

Take the adaptive first leaf A=(a,b) with b≥a, where the entries are its conditional probabilities of answer one. Put d=b−a. Suppose the policy next reads B after a zero and C after a one. Optimal final decisions can only improve on following A by reversing at a contrary answer. Write each chosen second channel in monotone orientation. The gains in *twice* the success probability on the two branches are respectively
`x=max(0,(1−b)v−(1−a)u)` for B=(u,v), and
`y=max(0,a(1−s)−b(1−t))` for C=(s,t).
An agreeing answer cannot reverse the posterior on a fair root with independently sampled leaf outputs. If a chosen branch has zero gain, its comparison can simply be omitted; a fixed pair does as well.

Let M be the larger of the two chosen channels' one-leaf discriminations v−u and t−s. Then x≤(1−b)M, y≤aM. The fixed pairs AB and AC can each keep one of the adaptive improvements, so the gain g measured in twice success is at most min(x,y), hence ≤(1−d)M/2. Another fixed bank can simply heed the better one-leaf test of strength M. Thus g≤d+x+y−M≤d(1−M). These arguments also cover B=C, in which case the gain is zero.

For fixed d, the upper envelope of min((1−d)M/2,d(1−M)) is at M=2d/(1+d), with value d(1−d)/(1+d). Maximize in d∈[0,1]: the optimum is at d=√2−1 and dividing the result by two gives the claimed gain.

For equality, pick a=(1−d)/2 and b=(1+d)/2. Use B=(0,M) and C=(1−M,1), M=2d/(1+d). Now x=y=(1−d)M/2. On the opposite branch for each fixed pair with A the possible reversal is exactly a tie because bM=d. The fixed BC pair has discrimination exactly M (its ambiguous transcript has identical likelihood); other fixed pairs on this three-leaf star do not exist. The two bounds therefore agree and are attained. Interior approximations keep all transition probabilities positive. Conversely equality in the two branch inequalities at this optimum requires the first channel symmetric and the two chosen tests one-sided up to relabeling, so strict positivity gives only a supremum.

The proof reduces arbitrary asymmetric channels to two coarse numbers: the first leaf's discrimination and the better second leaf's discrimination. The independent star geometry is essential to the branch inequalities.
