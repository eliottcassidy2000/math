# The fastest physical odd-wall reset need not buy even one safe step

2026-12-16. This is a theorem about capped even tapes. The finite prime-prefix check below is not a global cap. Inherit the distinctions between actual top input, prefix-apex driver, synchronized candidate set, and current height from [cap eight](https://github.com/eliottcassidy2000/math/blob/58b5d9eed8a881e315679f3b420101df2e7156d3/research/gilbreath-cap-eight-ordered-two-reset-and-wall-machine.md), [cap six](https://github.com/eliottcassidy2000/abstract-structures/blob/700ef8eee2909b735ed303e0b8049315e1e91760/abstract-concepts/gilbreath-cap-six-odd-wall-two-tap-reset.md), and the archive's midpoint-fold count. Here every attaining driver is produced by a literal top tape.

## Sharp reset and departure depths at every even cap

For an even cap C≥4, use an unknown odd anchor in {1,3,…,C−1}, even top inputs in [0,C], and absolute differences. Write h=ceil(log₂(C/2)). The earliest possible forced first singleton is exactly **h**; it can be reached at 1 using only strictly positive even top inputs. For **every even C≥8**, an attaining tape can be extended by one more strictly positive capped input so that every anchor immediately rises from 1 to 3. Thus the earliest possible departure following a first reset at 1 is exactly h+1.

Proof: an absolute fold f_c(x)=|x−c| is at most two-to-one, so cardinality cannot drop from C/2 to one in fewer than h folds. Use the actual descending top tape

    (2^h, 2^(h−1), …, 2).

Each adjacent difference in this geometric tape equals its right input. Hence the prefix apex at time j is exactly the j-th top entry, and every entry of the current *right edge* after the full tape is 2. The first driver 2^h sends the whole anchor set onto the odd heights from 1 to 2^h−1, because 2^h≤C≤2^(h+1) and the ascending upper portion cannot leave the reflected lower range. The other drivers are successive midpoints, giving 1 exactly at h. For C≥8 append top entry 2h+4, which is ≤C (at h=2 use C=8, and at h≥3 use C≥2^h+2). Folding it against h copies of 2 gives driver 4, so the next odd value is 3. This makes the earliest departure sharp even among strictly positive tapes. At cap 8, the attaining top tape (4,2,8) followed by all 8s actually oscillates forever after the reset: its even row after one fold is (2,6,0,0,…), and its leading pair subsequently alternates between (4,6) and (2,6). No new maximum enters.

The cap-eight ordered-valuation rule does not directly iterate to cap sixteen: the top (8,4,14) introduces valuations 3,2,1 in order but gives drivers (8,4,6), leaving the set {3,5}. The tape (8,4,2) has the same valuation order and gives a singleton. Thus a three-stage proof needs actual folds, not just a sequence of first valuation marks.

## Recognizing every fastest tape at power-of-two caps

If C=2^r, each of the earliest r−1 stages must halve the current image. For an interval of odd numbers of even size, all image points can have two preimages only by reflecting the whole interval in its midpoint. Thus the driver word is uniquely (2^(r−1), …, 2). The top word is far from unique. At the extension for desired driver d, the previous top entries are multiples of 2d, and the new entry is an odd multiple of d. Inductively this follows from the first-entry divisibility law: the new top entry must have the same signed residue up to sign as the new prefix apex modulo 2d.

There is an exact zero-count rule for the allowed odd multiples. Let E be the right edge of the already chosen top prefix, from top to bottom, and F(x) the composition of its absolute folds in that order. On any interval [2di,2d(i+1)], F is affine with slope ±1, because each breakpoint has a grid address: a preimage of a grid point under a fold centered at a grid point is again a grid point. The image of the midpoint equals d iff its endpoint images are 0 and 2d. In particular, if Z grid points have image zero, the number of allowed next inputs is exactly

    2Z − [F(0)=0] − [F(C)=0].

Distinct grid zeros cannot be adjacent. They can be found by a reverse tree rooted at zero, retaining nonnegative branches c±y at every fold (and values ≤C). This is an exact reusable next-address rule; the cardinality is not determined by the wall state alone. Fastest top-tape counts at C=4,8,16,32,64,128,256 are respectively 1,2,6,32,282,4148,102488, obtained by advancing the right edge for each valid odd midpoint. Already at cap 32 two prefixes with the same forced wall driver word admit different numbers of final inputs: 4 or 6.

## Leading prime prefix, finite check only

Use the first raw prime gap 1 as anchor and the subsequent actual even gaps as the top tail. For a chosen C, stop before the first even gap exceeding C. Advance the right edge as described above, and maintain the minimum and maximum of the candidate odd interval. At each fold, the endpoint farther from the even driver is the new maximum. The new minimum is 1 if the driver lies between the endpoints; otherwise it is the nearer endpoint distance. This gives the exact whole candidate set because a fold sends a step-two interval to a step-two interval. The following are number of usable even inputs / first sync index:

| C | 4 | 6 | 8 | 10 | 12 | 14 | 16 | 18 | 24 | 32 | 40 | 48 | 56 | 64 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| usable | 7 | 22 | 28 | 28 | 28 | 97 | 97 | 152 | 215 | 215 | 1829 | 2223 | 3383 | 3383 |
| first sync | 1 | 3 | 4 | 5 | 6 | 7 | 8 | 15 | 19 | 28 | 36 | 47 | 55 | 67 |

Every listed first sync is at 1 and none has a subsequent departure within its checked finite capped interval. This contrasts with the synthetic h+1 witnesses, but it proves no permanent cap or global leading-wall statement: beyond the first tall input the comparison must be restarted or supplied new information. The [late consecutive-prime patches](https://github.com/eliottcassidy2000/math/blob/1ef354165ddc5f8b029ef7d0a803aa044bf88892/research/gilbreath-consecutive-prime-patches-positive-distinct-exact-valuations.md) have different boundary quantifiers.

### Small exact replay

```js
function edgeAfter(E,x) {
  let next=[x];
  for(const b of E) {x=Math.abs(x-b); next.push(x);}
  return next;
}
function averageCaseNotUsed(C) {
  let frontier=[[]];
  for(let d=C/2;d>=2;d/=2) {
    const next=[];
    for(const E of frontier) for(let x=d;x<=C;x+=2*d) {
      const G=edgeAfter(E,x);
      if(G.at(-1)===d) next.push(G);
    }
    frontier=next;
  }
  return frontier.length;
}
const expected=[1,2,6,32,282,4148,102488];
for(let j=0;j<expected.length;j++)
  if(averageCaseNotUsed(2**(j+2))!==expected[j]) throw Error(j);
```

The archive connections are the first-entry cap-eight fold, cap-six permanence under positive inputs, and the [signed reverse-receipt prefix versus endpoint distinction](https://github.com/eliottcassidy2000/math/blob/81eb808116a1e1a23133baa6258d24f7f12640c7/research/collatz-first-spill-85-frontier-and-aliquot-double-inverse.md). The reverse grid zeros are legal physical top addresses, not selectable driver words.
