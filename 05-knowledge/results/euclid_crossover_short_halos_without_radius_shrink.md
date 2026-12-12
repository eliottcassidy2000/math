# A short-core hit covers a larger halo without shrinking the radius

At the central coupon crossover (v=V_r/2^msim kappa/m^2), the [growing short-factor result](https://app.slack.com/archives/C0CR5PHT4LR/p1797059212768439) covers all h-defects by shrinking the ball, with condition R g h=o(1), where g=1/2−r/m. A collective half-support argument gives a larger range at the **original** radius.

Take cores of half-period at most R=O(log m), and the halo consisting of all orbit classes within H flips of any such core. Suppose
```
H² R log(em/H)=o(m).
```
At the standard crossover bank size, either fixed or Poisson, with probability 1−m^(−A) for any fixed A for all sufficiently large m, every covered short core has its entire H-halo covered. In fact every individual root that hits that core is universal for its halo, up to the same exceptional probability. The result is about the short-bank halos and does not settle the all-class crossover.

## A uniform good hit on a core

Here g²m∼log m. For a uniform root in a radius-r ball of a core, write W for the flip count. Shell ratios show that W≥r−(C−1)gm/2 except with probability m^(−B), where C can be taken sufficiently large for any fixed B. Independently choose a Bernoulli support of density β=1/2−Cg. Its count is at most that lower shell cutoff except with probability m^(−B) as well, by the binomial lower-mean Chernoff bound. Coupling the two cardinalities with a shared uniform ordering of the coordinates ensures that the Bernoulli support is contained in the ball hit apart from these exceptions. This works for any specified center of the core orbit.

Fix a nonempty h-defect mask with h≤H. The physical short-core stabilizer supplies M=m/d translates, where d is the half-period. One translated defect mask needs at least half of its own support in the root's flip set: then the new distance is W+h−2·hits≤W≤r. For a Bernoulli support, this success has probability at least a fixed positive constant uniformly in h≤H. Indeed hg²=o(1), so the h-bit Bernoulli density β differs from fair bits by o(1) in total variation (the chi-square second moment is (1+4C²g²)^h).

The translates may overlap, but each coordinate belongs to at most h of the M labeled trials, by free action of the stabilizer on positions. Thus [read-h Hölder](https://arxiv.org/abs/1205.1478), as in [the moving-window read budget](https://github.com/eliottcassidy2000/math/commit/dfdd6521d991cfb76ef52cbadb9067b9355d54a5), bounds simultaneous failure by exp(−c M/h). It remains valid if some translates coincide, since input read count includes multiplicities. Union bound all h≤H and their supports:
```
Σ_(h≤H) binom(m,h) exp(−c m/(Rh))
 ≤ exp(H log(em/H)+log H−c m/(RH)).
```
Our condition makes this smaller than any negative power of m. Thus the conditional fraction of non-universal roots in each short radius-r ball is O(m^(−B)) for arbitrarily large prescribed B.

There are at most exp(O(R)) short centers. At the crossover the expected number of samples per ball is bounded, so a union bound over the expected number of bad hits is still O(m^(−A)) after choosing B large, both with a fixed number of iid roots and under Poissonization. On the complement, coverage of a core implies coverage of every orbit represented by any ≤H-defect support around it; the halo already includes the core.

## Consequence for the joint truncated product

In the established short-product range R=c log m/log log m, the permitted halo is now
```
H=o( sqrt(m log log m)/log m ).
```
For example H=floor(sqrt(m) (log log m)^(1/4)/log m) works. This is larger than the bound from requiring one deeper hit (R g H=o(1)). Since the loss is smaller than every negative power, replacing the short-core event by the halo event preserves its relative truncated divisor factor. The same replacement can be made in the known [joint short and internally generic fixed-bank bulk result](https://app.slack.com/archives/C0CR5PHT4LR/p1797059223468129), with no independence assumption for the halo errors. There can still be internally exceptional classes beyond these halos and proper periods beyond the cutoff.
