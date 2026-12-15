# Any fixed-width window can miss the cap-three persistence threshold

The [hidden-Markov example](https://github.com/eliottcassidy2000/math/blob/b790bbdb0c2c3b3e7108bb322547ea06adfc2cb6/research/gilbreath-cap-three-hidden-markov-critical-poisson-law.md) makes two statistics agree while the cap-three robust survival law differs. This construction makes **every** word frequency through any prescribed width r agree, exactly and simultaneously. It uses the ordinary [de Bruijn shift-register geometry](https://arxiv.org/abs/1108.5695), with different weighted edges.

## The two tapes

Fix r≥1 and a in (0,1). On each of the r residue classes modulo r run an independent fair stationary binary Markov chain with stay probability a. Interleave the chains in index order. The resulting tape is stationary under a unit shift: the lanes are identically distributed and mutually independent. Every consecutive block through length r is a fair independent word, since no two sites share a lane. At length r+1 the first and last sites agree with probability a. Equivalently the shift register appends the retiring bit XOR an independent Bernoulli(1−a) bit. The four states of the marked K4 are the two inputs jointly; the appended bit is still fair regardless of a, but the XOR of the retiring and appended bits is zero with probability a. The two equal-input cases therefore measure a.

For k≥r the all-zero window probability is
```
P(0^k) = 2^(−r) a^(k−r).
```
For any fixed erasure budget e and k>e, the unanchored deficiency probability is comparable to k^e a^k. Each word with ≤e ones changes at most 2e of the lag-r transitions relative to the all-zero word; the initial r-bit density remains exactly 2^(−r). Count these words by their mark positions. The same comparison holds with a prescribed predecessor 1. More explicitly, for fixed r,e the anchored deficiency probability is asymptotic to
```
2^(−r) (1−a) a^(−r) · ((1−a)/a)^(2e) · k^e a^k / e! .
```
Indeed, the anchored zero window has probability 2^(−r)(1−a)a^(k−r) for k≥r. For mark placements away from the first and last r sites with no two marks separated by r, each mark changes precisely two distinct 00 transitions into 01 and 10. The excluded placements are O(k^(e−1)) when e≥1, and each still has bounded likelihood ratio. Placements with fewer than e marks are lower order.

## Infinite criterion on the same fair local deck

The exact positive-mass criterion is no essential interval of length at most e and convergence of Σ ΔL_k k^e a^k. To see that the previous proof applies even though one-step register transitions have zeros, note two facts: (i) conditioning on any distinct past r-bit blocks changes the likelihood of a given full future word by at most a fixed factor, by comparing only its first r transitions; (ii) each lane mixes geometrically, so the register forgets its past in total variation at geometric rate in the number of r-step blocks. Fact (i) supplies the same all-one prefix argument for convergence. It also compares probabilities given a marked predecessor and arbitrary prefix with the unconditional probabilities: the predecessor has probability 1/2, and histories differ only through the first r future factors. Divergence follows by the marked-predecessor second moment: an earlier occurring deficient interval can contain at most e later occurring predecessors, and the total covariance of disjoint supports is O(mean) by (ii), since their separations from a fixed earlier interval are distinct. These arguments still hold after a fixed initial prefix.

Choose a=1/4 and a=3/4. For each r these tapes have identical fair width-r decks, yet a wall with record increments 2^k at its selected record starts has positive e-robust mass under the first and zero under the second. Begin the record tests after depth e and space the starts recursively so previous runs fit. Thus no fixed raw-window width, even with the complete word distribution within that width, determines this infinite capped-wall outcome. A specific named comparison at lag r sees the missing parameter immediately. This is a model separation, not a probability assumption or a cap for the actual primes.
