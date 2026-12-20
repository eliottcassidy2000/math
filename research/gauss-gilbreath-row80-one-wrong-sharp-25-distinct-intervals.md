# Row 80: the sharp 25-attempt one-lie certificate without rereads

On the 262,144-gap 47-wheel fixture, certifying the marked actual integer row 80 against one wrong interval bit takes **25 adaptive distinct intervals**. This closes the no-reread side of [Hadamard's 25-attempt reread result](https://github.com/eliottcassidy2000/math/blob/a9fed25511f6571bbef84e288a847be2bbc3cd76/research/hadamard-gilbreath-row80-adaptive-one-lie-cycle-reread.md). The lower bound in that note allows all interval endpoints and even exact sums. No raw magnitude or endpoint observation is used.

## The late alternate cut

The following 24 marks form a complete ordinary cut certificate: every local option still changing exact row 80 moves at least one, and all shifts at a named mark are zero or its signed unit. The signs are in units of two half-gap magnitudes.

```js
const marks=[[31554,-1],[99445,-1],[100985,-1],[104065,1],[104073,-1],[104077,1],[126171,1],[141332,-1],[149679,-1],[149687,1],[152542,-1],[157674,1],[161438,-1],[161445,1],[163628,1],[189715,-1],[202317,-1],[224659,-1],[225278,1],[225963,-1],[235564,-1],[235590,-1],[235563,1],[256419,-1]];
```

Cut **152548** is a conditional replacement for **152542**. It is always zero or negative. Every bad tape where 152542 is the only nonzero mark in the bank also shifts 152548 negatively. It need not equal 152542 on all other tapes. This weaker, conditional mark is sufficient.

The [110,284 local option replay](https://github.com/eliottcassidy2000/math/blob/be221769285ec7f445a5470a6841f49720cf63b9/research/heraclitus-gilbreath-wheel47-exact-binary-deadline-distribution.md) verifies the claim. Retain all local options by using `late.push` unconditionally, as in [Shannon's row-80 audit](https://github.com/eliottcassidy2000/math/blob/3a0074b5208ef106277df3ff91ca1dc3de946cb6/research/shannon-gilbreath-wheel47-row80-sharp-fourteen-interval-bits.md). Append this check in the same scope as the resulting v:

```js
const M=new Map(marks),twin=152548,y=152542;let count=0,bad=0;
for(const [g,t,E] of v.late){
 let h=0,k=0,hit=[],alt=0;
 for(let i=E[0];i<=E.at(-1);i++){
  if(E[k]===i){h+=v.d[i]/2;k++;}
  if(i+1===twin)alt=h;
  if(h&&M.has(i+1)){if(h!==M.get(i+1))throw Error("sign");hit.push(i+1);}
 }
 if(alt!==0&&alt!==-1)throw Error("alternate sign");
 if(t>80){
  bad++;if(!hit.length)throw Error("uncovered bad choice");
  if(hit.length===1&&hit[0]===y){count++;if(alt!==-1)throw Error("alternate missing");}
 }
}
if(v.late.length!==110284||bad!==4147||count!==512)throw Error("census");
```

The conditional statement for full tapes follows from group separation. If a full tape changes the row, at least one chosen local option is bad, and it moves a named mark. If the only nonzero mark is y, that bad option must be in y's group. Its shift at the replacement cut cannot be canceled by another group.

## Strategy

Order the 24 marks in a cycle, placing y last and choosing the signed local cyclic order

    ... 99445(−), 104077(+), 152542(−), 104065(+), 31554(−), ...

(the first cut is 104065, the second 31554; insert the other 19 marks in any order before 99445). A comparison means “does this half-open interval have the reference sum residue modulo 3?” The reference residue of each possible interval is precomputed from the true fixture. Because the shifts are in {−1,0,1}, a truthful comparison agrees exactly when its two shifts are equal. Every bad tape gives a nonconstant coloring: a constant coloring of this mixed-sign bank can only be zero, which is certified good.

Ask the cycle edges in the specified order, stopping at a second reported mismatch. If the first reported mismatch is at edge j≤22, discard that report and finish a **different** Hamilton cycle extending the j−1 already agreed edges, but excluding the suspicious edge. Explicitly, from the current end of the prefix path, exchange the next two as-yet unqueried vertices in the original cycle order and continue. The new cycle has 24 queried comparisons plus the discarded one. Certify if all its reports agree. Any bad coloring has at least two genuine mismatches on the new cycle, so one wrong report cannot disguise it.

If the first mismatch is at either of the last two edges, finish the original cycle; if there is exactly one reported mismatch, take the fresh interval obtained by replacing y in that mismatched edge with 152548. Certify only if it agrees. A bad tape with exactly one *reported* mismatch on the cycle must have exactly two genuine mismatches; the reported one is genuine and its single lie is already spent. Its colors are constant on the two arcs delimited by these edges. Around each of the last two original edges the signs alternate on both sides. Therefore a nonzero arc incident to that edge cannot extend to the immediate neighbor of its endpoint; if both endpoint arcs were nonzero they would both be singletons, impossible on the 24-cycle. Exactly one endpoint is nonzero, and all other marks are zero. If y is that endpoint, the alternate shifts negatively by the conditional test. If the positive endpoint is active, it disagrees with the nonpositive alternate regardless. Thus the fresh comparison rejects any bad tape in this branch. On the actual tape every follow-up agrees after its one wrong report.

With no mismatch the ordinary cycle already suffices. Each branch uses at most 25 **distinct** rank intervals. This is an exact finite acquisition theorem, not infinite Gilbreath renewal.

## Simultaneously shortest baseline cycle on these 24 marks

The alternating late splice does not cost any rank-span in the no-fault case. Take the two increasing paths between the extreme cuts:

```
31554 → 100985 → 104073 → 126171 → 149679 → 149687 → 152542 → 157674 → 161438 → 161445 → 189715 → 224659 → 225963 → 235564 → 256419
31554 → 99445 → 104065 → 104077 → 141332 → 163628 → 202317 → 225278 → 235563 → 235590 → 256419
```

Follow the first path up and the second path down, rotating to start at 157674. The last five cuts across the seam are 149679,149687,152542,157674,161438, with signs −,+,−,+,−. The same proof above applies using 157674 and 149687 as the two positive neighbors of 152542. This Hamilton cycle attains **both** shortest possible total rank span **449,730** and smallest possible maximum span **69,431**, among Hamilton cycles on this fixed set of cuts. The total lower bound is twice the distance between the extremes, since the two routes between them each have at least that length. For the bottleneck lower bound, remove cut 99445 from any Hamilton cycle. The resulting path is connected and must cross between its lowest vertex 31554 and some vertex of rank at least 100985, giving the bound 69431. The displayed paths meet both bounds by direct subtraction. These are baseline geometry bounds, not claims that a branch after a mismatch also minimizes length or that other cut covers cannot be shorter.
