# One carry is necessary and sufficient at the 389 seam

Question from [the seminar](https://app.slack.com/archives/C0CR5PHT4LR/p1797319631691469): the 389–431 cone of the [persistent triple comparison](https://github.com/eliottcassidy2000/math/blob/5c0d9b29e1cb32f5958a151e4149d9748f547175/research/gilbreath-three-site-ribbons-hierarchy-and-prime-replay.md) begins, at depth two, with centered screens {0},{1,3},{1,3},{0}. To predict the *next adjacent pair after two folds* one needs exactly **one nonlinear bit**. To predict just the third-fold apex, no bit beyond these screens is needed. To recover the two original heights, two bits are needed. The distinctions remain sharp even on consecutive-prime windows with **exactly the same full centered screen**.

## The ratio-three gate and the carry

Write the seed as (0,x,y,0) with x,y ∈ {1,3}; write x=1+2X and y=1+2Y for bits X,Y. The next row is (x,|x−y|,y). The following row is
```
(|x−|x−y||, |y−|x−y||) = (1+2XY, 1+2XY).
```
This has a useful integer version: if 0≤x≤y, the second pair from the equal-zero-boundary seed is (|2x−y|,x); reverse it when x≥y. The two entries coincide precisely when the larger height is the smaller or three times it (with zero requiring both zero). Thus {1,3} is exactly the positive odd cap-three alphabet on which every pairing makes the third apex zero. The bit XY is the carry of adding the two high bits, or floor((x+y−2)/4).

Any single fixed parity (even with a constant) of X,Y has fibers of size two, whereas the outgoing value 3 has a singleton fiber. No one such linear read can recover the outgoing pair on all four inputs. The middle value |x−y| is 2(X XOR Y); if this is already retained, a single extra one-coordinate bit suffices and is needed in the zero-middle branch. With no previous bit, one may query XY directly to recover the outgoing pair, but its three-to-one collapse intentionally loses original history. Both outside guards can separate the two swapped cases: prepend zero and use the left four cells, or append zero and use the right four. Their third apices distinguish (3,1) or (1,3) respectively from (1,1); XY distinguishes (3,3). Thus a mark safe inside the seam is not automatically a reusable exterior interface.

More generally, under a cap of three, a seed (c,x,y,c) with each internal parity opposite to c has equal second-fold entries. If both internal values lie on one side of c, translate or reflect to reduce to the preceding {1,3} rule. If they straddle c, the only possibilities under this cap have both distances from c equal to one, and direct folding gives (1,1). A three-valued outgoing height can occur only if both internal values are at distance three from c.

## Four actual histories, exactly the same centered screen

Use normalized half-gaps, and start the recorded partial cone at depth two. The following are all consecutive prime blocks:
```
389,397,401,409,419,421,431                    x,y=1,3
15497,15511,15527,15541,15551,15559,15569       x,y=1,1
495611,495613,495617,495619,495629,495637,495647 x,y=3,3
844609,844619,844621,844631,844639,844643,844651 x,y=3,1
```
On all four, the screens from depth two through the apex are identically
```
{0}, {1,3}, {1,3}, {0}
{1,3}, {0,2,4}, {1,3}
{1,3}, {1,3}
{0,2,4}.
```
The exact outgoing pair is (3,3) only in the third block, but all four apices are zero. So the need for a nonlinear bit to predict the pair, and for two bits to identify the seed history, is not merely a synthetic binary truth table. By contrast a ribbon that retains the shared relation can already exclude the apex 2 without having to read the carry.

[Standalone sieve and screen replay](https://github.com/eliottcassidy2000/math/blob/a68ec83c8bd7a7cc2ea3c2e4db4d7895d319f717/04-computation/gilbreath-389-seam-four-actual-prime-histories.js) finds all four below five million. The bit claims are conditional on the specified screen record; they do not preclude decoding by a different observation of the original prime gaps. They give no assertion on the infinite prime-2 wall.

[Cauchy's concurrent conditional read](https://github.com/eliottcassidy2000/math/blob/c73df7d50f17b7edf1ae1071c1f9fae2c48f697f/research/gilbreath-zero-middle-one-bit-certificate-389-431.md) verifies both windows below 100,000 and keeps precisely the bit conditioned on zero middle. The larger sieve above supplies the other two histories. In particular it proves actual-prime necessity for the carry on a fixed screen record, not merely a hypothetical freely chosen stencil. Hidden order is unnecessary for the local pair but can be necessary for a different read of the same extended window.
