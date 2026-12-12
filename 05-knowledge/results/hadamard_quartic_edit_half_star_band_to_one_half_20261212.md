# The exact half-star edit profile persists to h + floor(h/2) − 3

Let s be the minimum edit-support size up to switching and global reversal, and w₄ the number of differing simple four-cycle signs. Put h=floor((n−1)/2). The formula and equality cases of [Gauss's post-saturation band](https://github.com/eliottcassidy2000/math/commit/4c9d7ab7fbf043ce0711d1f72f138e6289353d0f) persist for **every h≥12 and 1≤t≤floor(h/2)−3**, with s=h+t:
```
min w₄ = s(n−3)(n−s−1) + 2(n−1)t(h−2).
```
Every minimum-support optimizer has an h-edge star; the t remaining edges form a star or, at t=3, a triangle, entirely inside the star's leaves, or entirely outside them if n is odd. The outside placement costs 4t more when n is even.

## Price the residual after reading its actual hub

In a minimum representative each degree is at most h. Let D be its maximum degree, take a hub of that actual degree (not degree h), and let H be the graph remaining after deleting it. Put r=s−D. Gauss's exact hub ledger is obtained by local counting and remains valid with D in place of h. Every crossing, outside, path, and cycle penalty outside the disjoint-pair term is nonnegative for D≤h. Hence, writing B=s(n−3)(n−s−1),
```
(w₄−B)/(2(n−1)) ≥ r(D−2) + [(n−5)/(n−1)] U_H.
```
Since degrees of H are at most D, the usual edge-pair ledger gives U_H ≥ max(0, r(r+1−2D)/2). Also (n−5)/(n−1)≥1−2/h. If D<h we need only show the resulting bound exceeds t(h−2). The difference at high D is paid by the actual hub; the difference at lower D is paid by the residual's *own* disjoint edge pairs.

Write F=2s²/9−th and z=h/2−t≥3. Then F=zh/3+2z²/9. If D≥s/3, use only r(D−2), a concave function of D. At D=s/3 its margin over t(h−2) is
```
F − 4s/3 + 2t = (z/3−1)h + 2z(z−3)/9 ≥ 0.
```
At D=h−1 the margin is h−t−3>0, so the interior is strict. If D=s/3 the discarded U_H term is positive, because r+1−2D=1. (If the interval [s/3,h−1] is empty there is nothing to check here.)

If D≤s/3 then r+1−2D≥1, and keeping the residual term gives
```
r(r−3)/2 − r(s+1−3D)/h.
```
This decreases in D throughout that range: its derivative is at most −2s/3+3/2+(4s+1)/h<0 for h≥12 and s≥h. At D=s/3 its margin is
```
F − s + 2t − 2s/(3h) = zh/3 + 2z²/9 − h/2 − z − 2s/(3h) > 0.
```
Indeed this is increasing in z≥3 with s=3h/2−z, and at z=3 is h/2−2+2/h>0. Thus every unsaturated hub is strictly excluded.

For D=h, the exact hub ledger gives the cited equality cases directly. They are minimum representatives for switching and reversal: singleton cuts cannot reduce them by their degree bound; larger cuts and the complement of any cut have size at least 2s in this range. This proves the full constrained profile, not a claim past this band.

The numerical inequality was also replayed exactly for every integer triple 12≤h≤450, 1≤t≤floor(h/2)−3, 1≤D<h (14,859,110 cases):
```js
let checks=0;
for(let h=12;h<=450;h++)for(let t=1;2*t<=h-6;t++)for(let D=1;D<h;D++){
 const s=h+t,r=s-D;
 const lhs=2*h*r*(D-2)+(h-2)*Math.max(0,r*(r+1-2*D));
 if(lhs<=2*h*t*(h-2))throw Error([h,t,D]);
 checks++;
}
if(checks!==14859110)throw Error(checks);
```
