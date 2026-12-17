# Two five-gap first-drop controls can share exactly two gaps

The [actual translated-window pair](https://github.com/eliottcassidy2000/math/blob/c1beb6091f4391799a38c875928a3cc2872f094c/research/gilbreath-unsigned-first-drop-moves-under-identical-valuation-triangles.md) and [arbitrary-precision admissible pair](https://github.com/eliottcassidy2000/math/blob/bcc60ae367a8fd13173f88d746d596cfa3cce649/research/gilbreath-width-five-arbitrary-digits-admissible-first-drop.md) compare separate prime windows. Here the two windows are glued into **one eight-gap tape**, passing all prime-tuple local tests jointly. Two shared gaps is best possible if the controls keep the first two and last gaps, the span, and positive first drops at different depths ≥2. This is an unconditional statement about admissibility and positive integer tapes, and a conditional statement about occurrence on actual consecutive primes.

## The overlap ceiling

Write the first top as (a,b,c,d,e). The second begins with the same a,b. If its start is one gap later, b=a, so its first difference drops from a>0 to zero. If it starts two gaps later, c=a. Then depth two is zero in the first triangle because the two early differences are identical. It either already dropped at depth one, or its first drop at depth two is to zero. Both cases violate the stated controls. A start three gaps later is therefore the earliest possible. This uses the *named* overlap, unlike simply equating separately selected modular shadows.

## Sharp shifted family

Let `q=2^s`, s≥3, and put `a=q+1, b=2q+6, c=4q+15`. Take the eight half-gap tape
```
(a,b,c,a,b,c+q,a−q,b).
```
The two windows (a,b,c,a,b) and (a,b,c+q,a−q,b) share the fourth and fifth named gaps of the first window. Their endpoint values and sum agree. Put P=b−a=q+5. Their unsigned left edges are
```
(a, P, P−1, 1, P−2)
(a, P, P+q−1, 1, P−2).
```
Thus the first drops are at depths two and three, both positive.

For the full triangles: the first difference rows are `(P,2P−1,3P−1,P)` and `(P,2P+q−1,3P+2q−1,P+q)`. The second rows are `(P−1,P,2P−1)` and `(P+q−1,P+q,2P+q−1)`. The last two rows agree exactly, and each changed entry in the top three rows is a multiple of q away from its mate. The original changed entries have valuations <3 (P≡5 mod 8, c and a are odd), so the whole valuation triangle agrees. Odd scaling preserves this apart from an overall odd factor; the common precision remains s.

Take s≡1 or 2 mod 4 and multiply all eight gaps by 3. The nine accumulated physical even offsets, starting at 0, then form an admissible set. At 2 and 3 this is automatic; at 5 and 7 it follows by the finite residue test below. All larger primes exceed the nine-site cardinality. The choice of s gives arbitrarily high common dyadic precision. More uniformly one could multiply by 3·5·7 and allow every s≥3.

For any fixed s, the usual conjecture on prime values of admissible linear tuples would realize this **as consecutive primes**, not just as nine primes with possible extra points between them. To see the distinction, for each unlisted even position between the first and last offsets choose its own prime larger than the span and impose a translation making that hole divisible by its assigned prime. The Chinese remainder theorem joins the assignments. None hits any of the nine named prime slots. Restricted to the resulting progression, the named forms are still admissible: the assigned primes are avoided identically and every other prime sees an invertible progression step. The conjecture then gives infinitely many translations with all nine named slots prime; take starts large enough that the forced holes are composite. No unconditional prime-tuple claim is used.

The bridge uses the [registered common support rule in Pell joins](https://github.com/eliottcassidy2000/math/blob/002fabd78610fec5e7a7e48458506d28a7e81891/research/collatz-winning-pair-exact-dyadic-rung-fibers.md), [physical displacement before normalization](https://github.com/eliottcassidy2000/math/blob/d4f802fce6fa84191e75a085772203577752685c/research/gilbreath-physically-marked-starts-primorial-exponent.md), and the [shared overlap cost in the runner bank](https://github.com/eliottcassidy2000/math/blob/e518e2d3695a0e7a28d5a9e6c66d6a6e14f8a660/research/lonely-runner-fixed-sixteenth-physical-primitive-bank-no-unit-minor.md). Here one very short shared segment suffices, and its composition with the two distinct interior carries is what sets the first-drop clock.

```js
// Exponents repeat mod lcm(ord_5(2),ord_7(2)) = 12.
for(let s=5;s<17;s++)if(s%4===1||s%4===2){
 const q=2**s,a=q+1,b=2*q+6,c=4*q+15;
 const gap=[a,b,c,a,b,c+q,a-q,b],P=[0];
 for(const t of gap)P.push(P.at(-1)+6*t);
 for(const p of [2,3,5,7])if(new Set(P.map(x=>x%p)).size===p)throw Error([s,p]);
}
```
