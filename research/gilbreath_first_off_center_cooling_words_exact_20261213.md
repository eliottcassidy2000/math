# Exactly two off-center words at the first cooling deficit

[The near-saturation classification](https://github.com/eliottcassidy2000/math/blob/595ce27bfd34ef3e1ed008bb42a84c50345c955d/research/hadamard_gilbreath_near_saturated_clocks_binary_partitions_20261213.md) forces the first crease to the midpoint at deficit less than 2H and shows one exception at equality. At the first exceptional span, **there are precisely two nonmidpoint words** for every t≥3:
```
L=(2^t−4)H,
first driver = a+L/2 ± H,
then drivers 2^(t−2)H, 2^(t−3)H, ..., H.
```
They send both ends of [a,a+L] to zero in t folds and cap the entire real interval at H. This classifies the nonmidpoint words only; it does not claim uniqueness among centered words at this span. Assume a≥0, H>0. The same proof works for real drivers; if a,H are integers, the two words are integral.

## Why the first crease shifts by exactly H

Put M=2^(t−1) and q=M/2. The map before the last fold has at most M strictly monotone pieces, of slopes ±1. Its endpoint heights equal the last driver, and all its heights lie within H of that driver. The two outside pieces thus have length at most H each, the interior pieces at most 2H. Since L=2(M−2)H, at least M−1 pieces are necessary.

The first crease is interior: otherwise the first fold is monotone and at most q pieces survive, strictly fewer than M−1. If all M pieces existed, full splitting would give q radial pieces on each side of the first crease, so the two radial endpoint distances lie in the same outer strictly monotone branch of the remaining pre-last map; their equal heights force a midpoint. Thus in the off-center case there are exactly M−1 pieces, and every piece saturates its length bound. The two sides of the first crease are restrictions of the same radial map, on [0,r] and [0,R] with r<R. That radial map has at most q pieces, so the sides have q−1 and q pieces respectively. Consequently r=(2q−3)H and R=(2q−1)H, hence the crease is displaced by exactly H from the midpoint.

## Why the tail is forced and works

On the longer side, counting from radius 0, the radial pre-last map has q−1 pieces of length 2H and a last piece of length H. All its t−2 folds achieve full doubling. On the longer side, the crease of the first radial fold splits the final q pieces into q/2 on each side, so it is at radius qH. The next new leftmost crease is at radius qH/2, and so on down to 2H. Their successive differences force the remaining pre-last drivers qH,qH/2,…,2H. These folds send [0,R] into [0,2H], attain 0 and 2H, and send both r and R to H: both are odd multiples of H and the pre-last drivers are even multiples of H. Thus the last driver must be H, and it indeed caps every height and sends both endpoints to zero. Swapping the signs of the initial displacement exchanges the longer and shorter sides without changing this argument.

Exact small replay: for t=3,4 and H=1,2,3 enumerate nonmidpoint first drivers and remaining pre-last drivers in [0,L], set the last driver equal to the first endpoint image, and require the other endpoint to have the same image and all integer inputs to end at most H. The full-splitting argument ensures pre-last drivers lie in that range, and folds have integral breakpoints so those integer checks certify the real interval. In each of the six cases the only off-center words are the two displayed. This is an abstract fold constraint, not a claim about availability at the prime deadline.
