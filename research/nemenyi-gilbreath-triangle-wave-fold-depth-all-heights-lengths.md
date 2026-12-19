# Marked triangle-wave fold depth at every height and length

The [dyadic three-height example](https://github.com/eliottcassidy2000/math/blob/7bf373f5b23a572d6b334ccd63d8a70c65004b97/research/euler-gilbreath-three-height-fold-sharp-depth.md) retains a named origin at the cost of a fold. Here is the exact cutoff at every height and every input length.

Fix a positive integer H. For integer inputs x=0,…,L let T(x)=dist(x,2H Z) and consider its complement H−T(x). A fold is x↦|x−c| at a freely chosen integer crease. For any t≥1 the maximum L with at most t folds is (2^t−1)H for T and 2^tH for H−T. Thus at L>H the respective minima are ceil(log₂(1+L/H)) and ceil(log₂(L/H)). The difference is one exactly in the last H units below each dyadic capacity, and zero otherwise. For 0≤L≤H the uncomplemented target is the identity and its complement costs one fold.

## Proof

Let P_t,Q_t be the two capacity lengths. Achievable lengths are initial segments, by restricting the same fold sequence. A nonshrinking fold on a consecutive interval is a translation or reflection; initial such folds can be absorbed into the first genuine crease by pulling its location back under that isometry. For L>H there has to be a genuine crease because the target turns.

The first genuine crease is a multiple mH: its two neighboring integer inputs are identified, so their target heights must match, which holds only at a turn. Its image interval is [0,max(mH,L−mH)]. The target on this interval keeps its orientation when m is even and switches orientation when m is odd, since T(mH±x) is T(x) or H−T(x), respectively. Conversely a fold sequence on that interval, with the required orientation, can be prepended by the specified crease.

For one fold the capacities are P_1=H and Q_1=2H: H−T is the fold at H on the longer interval, whereas the first turn of T is a peak, not a valley. At t≥2 the largest attainable length with a given suffix capacity R and crease parity is R+c, where c is the largest allowed crease at most R, because both sides must fit inside R. Inductively P_(t−1)=(2^(t−1)−1)H, Q_(t−1)=2^(t−1)H. For T the odd crease c=Q_(t−1)−H combined with the complemented suffix attains (2^t−1)H; the even alternative cannot exceed 2P_(t−1). For the complement the even crease c=Q_(t−1) attains 2^tH, and the other case cannot exceed 2P_(t−1). This proves both exact capacities.

This is a theorem about free integer creases and distinct marked orientations. It does not assert that actual prime gaps supply the optimal creases.
