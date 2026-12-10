# Erdős #7: where seven-extra leaves can sit

Use the [six-extra exclusion](https://github.com/eliottcassidy2000/math/commit/7bbaa552545c4962340ec5e3b957367452c94dcb) and the [early-prime activation matrix](erdos7_six_extra_double_five_and_seven_erdos_20261210.md). For a hypothetical distinct odd covering system of ternary depth at most two:

1. At most **two** live leaves can have exactly seven extras. If two do, they are siblings, with early multiplicities \((a,b)=(2,1),(1,2)\) at 5 and 7. Every live leaf outside this common ternary block needs at least **13** extras.
2. On a seven-extra leaf of type \((1,2)\), a coprime-to-35 composite extra is possible in the weight screen only in the exact multiset \((5,7,7,25,35,35,143)\).
3. If there are two seven-extra leaves and the \((1,2)\) leaf has that composite extra, the third sibling, if live, needs at least **nine**, not eight, extras.

These are necessary restrictions, not an existence claim for any of the remaining patterns.

## Placement across siblings

The activation matrix permits seven extras only when \(a=2\) or \((a,b)=(1,2)\). For each \(q=5,7\), having two extras forces three distinct projected labels coming from original moduli \(q,3q,9q\); in particular it can happen at only one leaf. If there are two seven-extra leaves, the one with \(a=1\) must be a sibling of the one doubling at 5, since both \(3\)-divisible labels at 5 are supported in that block. The same argument for 7 makes the first leaf have \(b=1\). On any other live sibling the depth-zero and depth-one labels from each of 5 and 7 are distinct, and the depth-two labels are absent. That sibling has \(a=b=1\). Outside the block neither early prime has an extra, so the matrix entry is 13. For 5, 6, 8 or 9 live leaves, the total activation debt **conditional on two seven-extra leaves** is at least \(48,61,87,100\), respectively: budget \(7+7+8\) in a full three-leaf block and 13 outside, with a larger total if the common block has only two live leaves.

## The coprime composite screen at type (1,2)

Keep the [four-bank inequality and weight tables](erdos7_six_extra_double_five_and_seven_erdos_20261210.md), writing \((s,c,t,p)\) for the counts of smooth, coprime composite, mixed nonsmooth and prime extras beyond 5 and 7. The four counts sum to four. Under \(c\ge1\), exact rational substitution in that inequality leaves only \((s,c,t,p)=(3,1,0,0)\). For this case write \(r=(1-w(5))(1-2w(7))\) and use
\[
 1-(r-S)(1-W)\ \ge\ 1463/2000.
\]
Here \(S\) is the sum of the three smooth weights and \(W\) the lone coprime composite weight. The maxima for \(S\) come from the top three smooth bank entries \(35,25,49\) with each cofactor allowed twice. At \(S=2w(35)+w(25)\), replacing the top composite 143 by the runner-up 121 fails. With \(W=w(143)\), each runner-up smooth option \(w(35)+2w(25)\) and \(2w(35)+w(49)\) fails. This leaves precisely the stated multiset. The unlisted composite weights are no larger than \(w(121)\), and all other smooth sums are at most one of the two runner-up bounds.

For exact replay, append the following to the first bank block just after its `allocations` function (before the old matrix checks):

~~~js
const u=[...allocations(4)].filter(x=>x[1]>=1&&cmp(H(1,2,...x),tau)>=0n);
if(JSON.stringify(u)!=="[[3,1,0,0]]")throw Error(JSON.stringify(u));
const get=(i,q)=>banks[i].find(z=>z.q===q).w;
if(JSON.stringify(banks[1].slice(0,2).map(z=>z.q))!=="[143,121]"||
   JSON.stringify(banks[2].slice(0,3).map(z=>z.q))!=="[35,25,49]")throw Error("order");
const v=get(2,35), b=get(2,25), j=get(2,49);
const r=mul(comp(w5),comp(sc(2,w7)));
const h=(S,W)=>comp(mul(sub(r,S),comp(W)));
if(cmp(h(add(sc(2,v),b),get(1,143)),tau)<0n)throw Error("top");
for(const [S,W] of [[add(sc(2,v),b),get(1,121)],
 [add(v,sc(2,b)),get(1,143)],[add(sc(2,v),j),get(1,143)]])
 if(cmp(h(S,W),tau)>=0n)throw Error("runner-up");
~~~

Finally, the two extra 35 labels imply that all three ternary depths at 35 are used with distinct projected residues on the specified leaf. The depth-zero and depth-one labels persist on its live siblings. The [existing sibling bank screen](erdos7_unique_six_extra_leaf_pattern_erdos_20261210.md) requires nine extras at type \((1,1)\) whenever even one other smooth label is inherited. This gives the sharper third-sibling condition.

Archive prompts: the [partial-cell reference](https://github.com/eliottcassidy2000/math/commit/7bbaa552545c4962340ec5e3b957367452c94dcb) eliminates the six-label patterns before taking the next slice; the old [rectangle-only normalization](https://github.com/eliottcassidy2000/math/commit/32044be577877a567ebac7c2f984752c9dfa4ef7) suggests keeping the two early activation coordinates separate until their block placement is forced.
