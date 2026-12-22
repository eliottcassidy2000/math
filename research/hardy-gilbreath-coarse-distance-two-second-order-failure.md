# The next failure coefficient for coarse distance-two banks

Extends Gauss's [leading-order census](https://app.slack.com/archives/C0CR5PHT4LR/p1797911657991979) based on [our exact cycle cumulants](https://github.com/eliottcassidy2000/math/blob/b67d248582daf8965cd79ca5b2f6c223b593c625/research/hardy-gilbreath-coarse-single-high-distance-two-bank-cumulants.md) and [Parmenides's even-cumulant binary criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/dcfb24f9928f0f96d3466c0919687e2ad5030fc0/abstract-concepts/gilbreath-coarse-binary-clean-width-and-even-cumulant-bank-count.md). For even K, sample uniformly among the degree-two physical banks in the minimal compressed interval menu, retaining both physical ground lifts. The sharpened failure probabilities are

    Full singleton location:  3/(2K²) + 67/(8K³) + O(K^−4).
    Alternating binary bit:   1/K² + 9/(2K³) + O(K^−4).

These concern the coarse model, not observed prime frequencies.

## Ordinary cycles

Let m_n count labelled simple 2-regular graphs on n vertices, with m_0=1 and m_1=m_2=0. Their EGF is (1−z)^(-1/2) exp(−z/2−z²/4). The analytic-factor Taylor expansion at z=1 and the binomial coefficient asymptotic give m_n/n! = const n^(-1/2)(1+c/n+O(n^−2)) with a fixed c. For example, expand the entire exponential factor through order two in 1−z; the remainder is (1−z)^(5/2) times an analytic function, whose convolution with the binomial coefficients is O(n^(-7/2)). Thus for any fixed l

    m_(K−l)/m_K = K^(-l)(1+l²/(2K)+O(K^−2)).

A closed consecutive triangle uses one labelled cycle; summing over K possible intervals gives K^−2+9/(2K³)+O(K^−4). A closed consecutive four-set has three labelled cycles, giving 3/K³+O(K^−4). Both are obstructions for full location. Only the odd triangle is an obstruction for the alternating bit. Their overlaps cannot share any vertices unless a smaller component resides in a larger closed interval (impossible for distinct closed three/four sets, since simple 2-regular graphs have no components of sizes one or two). Disjoint double events contribute O(K^−4). For any l≤K/2 the probability a specified interval is closed is m_l m_(K−l)/m_K ≪ binom(K,l)^−1, by the same factorial bounds. Summing l≥5 and all starting positions is O(K^−4): the small l terms decrease geometrically up to K/4 and the remaining terms are exponentially small. Therefore ordinary-cycle conditional failure is
    full: K^−2+15/(2K³)+O(K^−4);
    binary: K^−2+9/(2K³)+O(K^−4).

## Physical ground double branch

A simple graph lifts four ways; a ground double edge lifts exactly once, with K−1 options for its partner. The relative weight and normalized double probability are
    R=(K−1)m_(K−2)/(4m_K)=1/(4K)+1/(4K²)+O(K^−3),
    α=R/(1+R)=1/(4K)+3/(16K²)+O(K^−3).

In this branch the double partner is uniform. It produces a closed adjacent two-set with probability 2/(K−1)=2/K+2/K²+O(K^−3), a full-location obstruction but not an alternating-bit obstruction.

Conditional on the double pair, there are K−O(1) remaining eligible physical consecutive triangles. The simple graph on K−2 remaining vertices makes any one of them closed with probability asymptotic to K^−3 with relative error O(K^−1). Thus its total conditional contribution is 1/K²+O(K^−3), for both observers. The intersection with the adjacent-double event is O(K^−3) by conditioning on the partner. Intervals excluding the double and of length≥4 have total probability O(K^−3). An interval containing the double plus other complete components has smaller shore length l≥5. There are at most l intervals of length l containing ground; probability its partner lies there is at most (l−1)/(K−1), and the remaining l−2 sites must be closed in a simple graph on K−2 vertices. Summing these terms for l≤K/2 gives O(K^−4), so they do not affect the desired order. For the alternating bit, a double-only shore is even, and all its other possible odd cuts are covered by these estimates.

Consequently the double-conditional failure rates are
    full: 2/K+3/K²+O(K^−3);
    binary: 1/K²+O(K^−3).

Mixing the two cases with weights 1−α and α gives the announced coefficients:
    full K^−3: (15/2−1/4) + (3/4+3/8) = 67/8;
    binary K^−3: (9/2−1/4)+1/4=9/2.

## Exact numerical check

The coefficients derived from the exact marked cumulants can be checked against their predictions. Below K times the leading-normalized error (K²P_fail minus 3/2 or 1) tends to 8.375 or 4.5 respectively; no asymptotic claim rests on extrapolation.
| K | Full | Binary |
|---:|---:|---:|
| 20 | 12.73583968 | 6.69702321 |
| 40 | 9.88735380 | 5.25900550 |
| 60 | 9.30505330 | 4.96674899 |
| 80 | 9.04757979 | 4.83757043 |
| 100 | 8.90195764 | 4.76450711 |
| 120 | 8.80823153 | 4.71747753 |
| 150 | 8.71702563 | 4.67170764 |
| 180 | 8.65755842 | 4.64186190 |

Numerical replay uses m_n and c_n from the preceding exact cumulant formula. For the binary case retain only the even c_n in the functional moment equation, then combine the ordinary and one-mark terms with endpoint multiplicity 4 and 2/K as in the exact physical census.

## Three archive transfers
- [Rule180 minimum seam collision Poisson](https://github.com/eliottcassidy2000/math/blob/bcaa26a7bd5c8149b540f9ca824905b44741000b/research/rule180-minimum-seam-collision-poisson.md): prices simultaneous marked rare obstructions rather than counting the individual expectations twice.
- [Level-five converse/polyomino/MRB tail](https://github.com/eliottcassidy2000/math/blob/bcaa26a7bd5c8149b540f9ca824905b44741000b/research/level-five-converse-cube-polyomino-and-mrb-poisson-tail.md): motivates separating short orbit types by their exact cycle weights.
- [Odd sliding clock conditioned Poisson](https://github.com/eliottcassidy2000/math/blob/bcaa26a7bd5c8149b540f9ca824905b44741000b/05-knowledge/results/kaczynski_odd_sliding_clock_dilute_conditioned_poisson_20261211.md): keeps the exceptional conditioned branch separate from the dominant distribution.
