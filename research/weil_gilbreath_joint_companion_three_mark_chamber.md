# The two depth-161 breakers share a three-mark chamber

Keep the already verified consecutive-prime depth-153 background from the [joint cone replay](https://github.com/eliottcassidy2000/math/blob/feefc60ac423f664182fc0322779180bf5b4ecb2/research/weil_gilbreath_two_cap_breakers_exact_joint_coordinate_marks.md), but allow three independent nonnegative marks in it:
```
(a,0,2,2,w,0,4,0,h,2,0,2,0).
```
The true marks are (10,12,24). The synthetic raw-gap edit from 180 to 178 gives (0,16,22) on this same marked chart, with its other ten entries unchanged. This extends [the one-cone companion law](https://github.com/eliottcassidy2000/math/blob/35a6f004fc92e5d44eac33aaddc3f50b56c8552/research/gilbreath_first_depth161_breaker_companion_controls_reverse_response.md), not the actual-prime restriction on varying the raw gap.

Put u=h−w−4 and T(x)=||x−2|−2|. **For every real a≥0, w≥12, h≥w+4**, eight folds give the complete five-cell row
```
( |u − T(|T(a)−(w−4)|)|, 2, 2, 0, w−4 ).
```
In particular the energetic mark h disappears from the right apex, but it need not disappear from the left. If a=10 the left formula simplifies to |h−w−4−|w−14||, so the relatively simple |h−18| law only applies on 12≤w≤14.

## Proof and typed read

For the tail beginning at the second slot, put v=w−12≥0 and express h=u+v+16. Run seven differences on the affine triples in (u,v,1). All subtraction signs in that tail are constant on the quadrant, and the seven letters met by the leftmost surviving lineage, plus its final eighth partner, are
```
0, 2, 2, w−4, 0, 2, 2, u.
```
The five partners in the depth-160 tail, from left to right, are u, u+2, u, u, u+w−4. This gives the four other depth-161 cells directly. Applying the eight successive left folds to a gives the displayed first cell. This is a proof for all reals in the chamber; the finite replay only checks the algebra independently.

After measuring w, define C=T(|T(a)−(w−4)|). The right breach above six follows throughout this chamber. The left breach above four fails exactly when u is within four of C. The pair decision is therefore one bounded-band test on the hot mark, not recovery of h. On the actual w=12,h=24 chart and on a≡2 mod 4 with 0≤a≤24, the unique obstruction to the true pair (6,8) is a=22, which gives (2,8). A lone veto on that companion slot suffices instead of an exact magnitude. At the synthetic (0,16,22) the formula gives (6,12). Both examples preserve the marks needed by the test, not the primality of the edited array.

The [joint-gap saturation and prime wheel argument](https://github.com/eliottcassidy2000/math/blob/3bdb4e26171017b45d65e4bec8f2cb6b1220171f/research/gilbreath_shared_depth161_gap_exact_saturation_and_prime_wheel_20261215.md) is a different quantifier: freeze all other raw gaps and preserve primality. The two-stage [seven-cell signed/sum chamber](https://github.com/eliottcassidy2000/math/blob/e53f56ead0b473cc61d8d443b9dda787301c70d3/research/gilbreath_seven_cell_exact_signed_magnitude_chamber_20261215.md) likewise needs an auxiliary band test outside its simple signed region. The [chronology slab](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/chronology-two-center-rank-slab.md) is useful bookkeeping for the two boundaries of that band, while the [projected-union tag](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/branch-forgetting-apex-union-tag-reuse.md) is not: keeping the left and right apex named is essential here. The [carry/address card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/figurate-four-zero-grid-curried-gilbreath-carry.md) explains why position-preserving parity is insufficient when exact folds still encounter ordered magnitudes. None of these tests bounds actual prime gaps or closes the infinite cap-six handoff.

## Replay
```js
function T(x){return Math.abs(Math.abs(x-2)-2);}
function test(a,w,h){let B=[a,0,2,2,w,0,4,0,h,2,0,2,0];for(let k=0;k<8;k++)B=B.slice(1).map((x,i)=>Math.abs(x-B[i]));const u=h-w-4, A=T(Math.abs(T(a)-(w-4)));return [B,[Math.abs(u-A),2,2,0,w-4]];}
let n=0;
for(let a=0;a<=56;a++)for(let w=12;w<=36;w++)for(let h=w+4;h<=80;h++){let [x,y]=test(a,w,h);if(String(x)!==String(y))throw Error([a,w,h,x,y]);n++;}
for(let a=2;a<=24;a+=4)console.log(a,test(a,12,24)[0]);
console.log(n);
```
