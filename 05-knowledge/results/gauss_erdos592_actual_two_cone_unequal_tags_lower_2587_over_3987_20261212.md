# Unequal tag masses improve Darby's actual two-cone repair to 2587/3987

2026-12-12. Extends [Littlewood's sharp balanced three/four mixture model](https://github.com/eliottcassidy2000/math/commit/8524015d6d4cf73fd3cbf71e04c57e8327995f58). Use the same [actual role-swap star](https://github.com/eliottcassidy2000/math/commit/cab6bef115d3be713f236de2e5d591246b8f83bf). On every finite named two-cone union with that overlap, there is a triangle-free law retaining each edge with probability at least **2587/3987≈0.648858791**, improving 226/349 by 1801/1391463. There is no claim of sharpness among all unequal palettes, or that the lower bound extends to full Darby.

## Two different four-level roles

Use these ordered tag components in the **outer** cone:
* Three equal levels with probability p=1431/3987.
* Four levels with masses (1/3,1/3,1/6,1/6) with probability 1−p.

An ordinary spoke is omitted on a strict tag increase. Within a cone a link is allowed if either spoke is omitted. For any fixed distribution the omission probability q is e₂ of the masses; both incident spokes are omitted with probability e₃. For the unequal four-level law q=13/36 and e₃=1/18, so S=23/36 and L=2/3. For the equal three-level law S=2/3 and L=17/27. Consequently with D=3987 the mixture's ordinary spoke retention is r=2587/D, and the outer allowed link (hence shared star) retention is L=2605/D. Put d=L−r=18/D.

On the **inner** ordinary tail use balanced three levels with probability p_in=2283/D, and balanced four with probability 1−p_in. Inner ordinary spokes have retention r; its ordinary links are above r, by the usual two-term formula.

## Spend headroom on the shared omission rate

In the outer graph, look at the shared star's conditional omission rate a. For a pivot tag whose cumulative mass is u, its rate on seeds where the preceding spoke is present is u, and the corresponding mass is the pivot's tag mass times the probability of that preceding spoke being present. On seeds where the preceding spoke is absent, the rate is zero. For the unequal four-level component the nonzero rate/mass pairs are
```
(1/3,1/3), (2/3,2/9), (5/6,1/18), (1,1/36).
```
For three levels they are (1/3,1/3), (2/3,2/9), (1,1/9). Thus the mass at rate 1/3 is exactly 1/3, independently of the outer mixture. For g_K(a), the maximum mixed-link gain from omitting the special spoke at rate a, use the usual polygon: g_K(j/K)=j/K−j(j−1)/(2K²). Applying g₃ to the outer rate law gives G=(93+7p)/324: the component means are 31/108 and 25/81.

Move 4d=72/D probability from the rate-zero atom to rate 1/4, leaving the other atoms unchanged. This increases the mean omission by exactly d and raises E g₃ by d, because g₃ has slope one there. On the moved and unmoved low-rate seeds, g₃=g₄. Their total probability is the original zero mass. Fill the inner four-tag quota first with these low-rate seeds, then with the cheapest further atom, 1/3. This is possible since the shortfall is at most 1/3. At rate 1/3 the cost g₃−g₄ is exactly 1/48.

**Accounting note.** The zero mass is the outer ordinary *spoke omission* q_out=1−S=1400/D, not the shared-star omission 1−L; the mean shared-star rate before moving mass is 1−L. These are distinct. The four-tag quota is 1704/D, so the shortfall charged at 1/3 is 304/D. With q_in=1400/D, the mixed-link retention in the inner cone is
```
q_in + G + d − (304/D)/48 = 2587/D.
```
Here the special omission rule fills tags with the largest values of 1−outdegree first, fractionally in a tie class if needed. The regime assignment depends only on the global seed specifying the star rates; conditional on that seed the ordinary tail tags are still i.i.d. and uniformly distributed in their assigned alphabet.

Couple the old outer rates and new inner rates by leaving every seed except the moved zero mass unchanged. On each seed share independent uniforms across edges of the star. Since the new omission rate is never smaller, the retained inner bits are a subset of the old allowed outer bits. Keep that subset. Its retention is exactly L−d=r. Condition the other edges of each cone on their shared sequence when forming the joint law; deletes only reduce outer edges. The cited actual two-cone union has every named triangle inside one cone, so this gluing creates none. This exhibits the claimed lower bound (not an upper bound for the broader class).

```js
const ok=x=>{if(!x)throw Error("failed")};
const D=3987n,r=2587n,p=1431n, pin=2283n,Q=1400n,L=2605n,d=18n;
ok(36n*r===23n*D+p);
ok(24n*r===15n*D+pin);
ok(27n*L===18n*D-p);
ok(Q+r===D&&L-d===r);
const Gnum=93n*D+7n*p,Gden=324n*D;
const pay=D-pin-Q;
ok(pay===304n&&pay*3n<=D&&4n*d<=Q);
ok(1296n*(Q+d-r)+4n*Gnum-27n*pay===0n); // q+G+d−pay/(48D)=r/D
ok(297n*D-25n*pin>=432n*r);           // inner ordinary links
ok(349n*r-226n*D===1801n);
console.log({retention:"2587/3987",outerRegime3:"1431/3987",innerRegime3:"2283/3987",increase:"1801/1391463"});
```
