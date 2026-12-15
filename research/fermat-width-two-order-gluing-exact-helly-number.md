# Exact Helly number for two minority rail steps

The [minimal-cut dictionary](https://github.com/eliottcassidy2000/math/blob/512a42f4935b26a06b6c8bccac35c226fda11008/research/fermat-one-switch-rail-interval-gluing-and-cut-helly.md) and [large-cut construction](https://github.com/eliottcassidy2000/math/blob/73d791e1ed84fbf1cee3e19be4fb7bf7e59f7d8f/research/fermat-rail-width-two-unbounded-order-obstruction.md) imply a lower bound b+1 on a 2×b rectangle. It is **exactly b+1** for every b≥1.

Write x≤y for the heights of the two rightward steps. Only the lowest rejection α in column zero and the highest rejection β in column two can be essential. Use α=b+1 or β=−1 if that column is clear. Put A=α−1, B=β+1. An allowed route must have x≤A, y≥B, and no central rejection in [x,y]. An endpoint rejection is a singleton cut, so assume A,B are both in [0,b].

If B≤A, a cut must reject every middle height in [B,A], by testing x=y at each such height. Those rejections also suffice, as every permissible [x,y] meets [B,A]. A minimal cut thus has at most A−B+1 middle rejections plus its outer rejections. Each outer rejection reduces the possible length of [B,A] by at least one compared with the clear outer columns. Total size is at most b+1.

If A<B, every permissible route includes [A,B] and x=A,y=B is allowed by the outer columns. So at least one central rejection is needed there and any one suffices: a minimal cut has size at most three. This is at most b+1 if b≥2; b=1 is the transposed single-minority interval theorem. Equality is attained by rejecting the middle column alone, since each height has a private route crossing both steps there.

The exact register for arbitrarily many charts is therefore the two extremal outer bounds and the union of central rejections. The local mask count and CRT realize the sharp obstruction at actual good primes, which is not an integer-square existence assertion.
