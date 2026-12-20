# Row 80: 25 adaptive intervals correct one wrong report without rereading

The sharp adaptive budget is **25 distinct interval bits** for certifying the actual row 80 on the 262,144-gap, standard-band, linked 47-wheel fixture with one silent wrong reply. There are no extra prime or exact gap reads. The earlier [25-attempt result](https://github.com/eliottcassidy2000/math/blob/a9fed25511f6571bbef84e288a847be2bbc3cd76/research/hadamard-gilbreath-row80-adaptive-one-lie-cycle-reread.md) permits a reread of the mismatching interval. Here a genuinely different interval suffices even at the final branch.

## Three ingredients already certified arithmetically

Use the [24 signed marks and 24 disjoint witnesses](https://github.com/eliottcassidy2000/math/blob/7f078d3213ff4dd48ccf6ddcd28f44a08fc9b94e/research/hadamard-gilbreath-row80-fixed-interval-mixed-fault-circulants.md). An interval bit tells whether its two cut displacements agree mod 3. On each named mark, displacement is 0 or its fixed sign; both signs occur, and any bad tape has a nonconstant coloring of these marks. Let \(u=152548\) be negative, \(s=152542\) its spare in group 3740, and \(v=235563\) be positive.

The [signed-cover replay](https://github.com/eliottcassidy2000/math/blob/d531031195f588a3f07bff1e4754681a70cec6a0/research/lagrange-gilbreath-row80-sharp-fourteen-interval-bits.md) supplies the additional relation (a direct independent replay is below): every legal option in group 3740 has shift 0 or −1 at \(s\), and **every bad option in that group shifts both \(s\) and \(u\) by −1**. All other groups are independently certified by their own marks. In particular, if a bad tape shifts only \(u\) among the 24 chosen marks, it must come from a bad choice in group 3740 and also shifts \(s\). The spare itself is not one of the 24 marks.

## Strategy

Take the cycle with order
```
152548,104065,31554,99445,100985,104073,104077,126171,
141332,149679,149687,157674,161438,161445,163628,189715,
202317,224659,225278,225963,235564,235590,256419,235563
```
and back to 152548. The cycle’s first two marks have opposite signs, and it closes from positive \(v\) to negative \(u\). Ask the cycle edges in any order **except reserve the following three pairwise vertex-disjoint edges for last**: 189715–202317, 104065–31554, and finally \(v\)–\(u\). On any transcript with zero mismatches, accept after 24.

* If the first mismatch comes before query 24, complete the already agreed edges to a new Hamilton cycle avoiding the mismatching edge. Ask only the missing edges of that new cycle. A second mismatching report rules out the actual tape. If there is none, all 24 answers on the new cycle agree, impossible for any nonconstant bad coloring under one lie. This takes at most 25 attempts.
* If the first mismatch comes at query 24, ask the fresh interval \(s\)–\(v\). Any bad tape still possible must differ on exactly two comparisons of the old cycle, one of them the closing edge. Indeed any nonconstant cycle coloring differs at least twice, and only one report was negative. Thus there are exactly two constant runs when the cycle is cut at the closing edge. If \(u\) is shifted, the opposite sign at the next mark forces its nonzero run to have length one. The other run is zero because it contains negative marks as well as positive ones. Then only \(u\) shifts among the 24, so \(s\) shifts and \(v\) does not. If \(u\) is unshifted, the closing mismatch makes \(v\) positive; \(s\) cannot be positive. In either case the fresh comparison differs from the true-tape answer. The bad tape and the actual tape have both already spent their allowed lie, so this last comparison separates them.

For the completion in the first case, the agreed edges are disjoint paths, counting isolated vertices as paths. If there are at least four paths, order them cyclically so the paths joined by the forbidden edge are not adjacent. For two or three paths, the reserved three pairwise disjoint edges ensure every path is nontrivial; reversing a path orientation avoids the forbidden endpoint connection. All queried intervals are distinct.

## Sharpness

After 23 honest replies, some one of the 24 disjoint witnesses disagrees with at most one reply: each interval can distinguish at most two witnesses. Its answer to query 24 is compatible with both inputs, using at most one lie on each side. If a strategy stops earlier, the same incidence argument gives a surviving bad witness. Thus 24 attempts are impossible even for arbitrary endpoints and full integer sums. The 25 distinct bit strategy attains that lower bound.

## Check the spare

Use the complete record `G=[group,[[edit sites,extinction depth,signed edits],...]]` from the pinned fixed-bank replay. This is the only additional arithmetic check beyond the known cut cover.
```js
const R=new Map(G).get(3740);
let n=0;
for(const [v,d,a] of R){
 const shift=c=>v.reduce((s,i,j)=>s+(i<c?a[j]:0),0);
 if(![0,-1].includes(shift(152542)))throw Error("spare sign");
 if(d>80){
  if(shift(152542)!==-1 || shift(152548)!==-1)throw Error("spare not forced");
  n++;
 }
}
if(!n)throw Error("missing witnesses");
```

This is a finite noisy-observer result. It does not address prime adjacency or infinite renewal.
