# Turning Pascal runs cancel one atom at each corner

The [moving-path Pascal basis](https://github.com/eliottcassidy2000/math/blob/93188ee4010cd530ac07b53c7f5c854cad6ee2f9/research/gilbreath-prime2-turning-route-pascal-tariff-and-free-corners.md) bounds parity rank by the number of same-direction active runs. At a turn **inside an odd-height run**, its two apparent boundary atoms are not independent: their sum is one Pascal atom of degree one less. Combining this with [the high-address depth projection](https://github.com/eliottcassidy2000/math/blob/7750e7227e6316c030aec7523fd786f3955d506b/research/gilbreath-prime2-free-odd-turns-after-depth-cut.md) yields a substantially stronger actual failure geometry.

Under the published half-gap cap 738 and the actual width-8192 terminal anchor, a prospective first nonbinary wall cell at depth at least 134,482,470 requires at least **1,968 free odd turns inside its terminal collar strictly after age 16,777,215**, and at least one strictly after **49,012,735**. Neither earlier turns nor an outer cone can pay these debts.

## Exact cancellation at a change of side

Grow the supporting intervals I_m=[L_m,R_m] with R_m−L_m=m. Write w_m for the parity of the path value. As before a right-growth step contributes B_m(i)=binom(i−L_m,m), and a left step contributes binom(R_m−i,m), with coefficient w_m. Every same-direction stretch with all marks one telescopes to two binomial atoms at its start and end.

At a turn between steps m and m+1 with both marks one, one terminal atom and the next initial atom have sum
```
binom(i−L_m−1,m) + binom(R_m−i−1,m)
 = binom(i−L_m−1,m) + binom(i−L_m,m)
 = binom(i−L_m−1,m−1)   in F₂.
```
The first equality uses R_m=L_m+m and generalized binomial reflection, and the second uses Pascal. The term on the left is the same for either direction of turn: the relevant L or R endpoint is preserved by the next step. Hence each full odd run contributes just its two exterior atoms plus **one** atom per internal turn. The statement also holds for an odd run clipped by a chosen depth cutoff, since clipping changes only an exterior atom.

## Improved cut tariff

Suppose a rectangle of width P=2^a and rank r is contained in the source interval of a marked larger-parent path. Its row stride is P or 2P. Discard every path term through age t by taking k=ceil((t+1)/P) forward differences in the high rectangle address. The projected rank is at least r−k and every degree-m term with m≤t is killed by the high-digit Lucas factor. Every remaining translated/reflected Pascal atom has rank at most two (one low-address carry cut) even before projection.

On the surviving path let F count odd sibling tolls, L be the total integer loss, and V count direction changes between consecutive marked steps both of whose heights are odd. The number of odd runs is at most floor(F/2)+1. Our atom cancellation gives
```
r−k ≤ 2V + 4(floor(F/2)+1).
```
Even positive tolls spoil at most L−F of the active turns, since each costs at least two and touches at most two turns. Odd tolls spoil at most ceil(F/2) of them, since they can only enter an active turn as its first toll, changing parity from 0 to 1. Subtracting gives the exact sufficient lower bound
```
free odd turns after t ≥ ceil((r−k)/2) − 2 − L − floor(F/2)
                       ≥ ceil((r−k)/2) − 2 − L − floor(L/2).
```
Read negative lower bounds as zero. This is a signed two-surface cancellation before taking ranks, not an assumption that the path can be straightened.

## Put the credit inside the terminal collar

Let d be the first nonbinary wall depth and s its last earlier 1. At age s the cone entering d has top (1,…,1,h+1). Its marked larger-parent branch starts at the rightmost h+1, where h≥2 is the arriving wall height. The whole later march is rightmost and has only the first toll, equal to 1. Apply the cut tariff to the subpath ending at that marked h+1, **not** to the full cone. Its raw source interval is the terminal collar [d−s,d]. The [actual two-selector rank certificate](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-two-selector-8192-physical-collar-mass.md) supplies rank 8192 on a physical complete-block ribbon within that interval, with the corrected endpoint removed (this is the age-zero full-width ribbon also used for straight terminal rays). It also gives s≥67,108,864. Thus both depth cuts below are inside the terminal subpath. Since the raw half-gap cap is 738 by the [published consecutive-gap census](https://www.ams.org/mcom/2014-83-288/S0025-5718-2013-02787-1/S0025-5718-2013-02787-1.pdf), the terminal subpath loss satisfies L≤738−3=735.

- At t=16,777,215, k=2048 and the projected rank is ≥6144. The count is at least 3072−2−735−367 = **1,968**.
- At t=49,012,735, k=5983 and the projected rank is ≥2209. The count is at least 1105−2−735−367 = **1**.

These are necessary arithmetic constraints in the published gap-cap range, not an assertion of failure or a complete proof. The [gcd theorem on free runs](https://github.com/eliottcassidy2000/math/blob/3d852b0e62aaa285761adce3a93a1851b336f7c2/research/gilbreath-free-odd-corners-divisible-cones-and-20-million-census.md) turns the remaining corners into literal height-divisible cones. A proof still needs to rule out their late placement on the actual prime wall, or find an independent way around it.

Archive transfers: [Mac Lane's pentagon and the excess ideal](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) motivate retaining the overlap formula before charging costs; [Rule 30's across-fold seam](https://github.com/eliottcassidy2000/math/commit/830a3e0a544bacc63ea0ad4ff0d84c9bc95952f7) motivates looking for the missing cross-direction term; [the 2048-column prime anchor](https://github.com/eliottcassidy2000/math/blob/401ea0161e313fb06e56e8e5883113570c5208dd/research/gilbreath-prime2-every-later-edge-2048-parity-budget.md) keeps the physical endpoint fixed during the projection.
