# The fourth rank deadline for arbitrary monotone slices

The adjacent edit maximizes **every** rank tail through deadline four, even when some slices have multiple collisions. This extends the [first-three-deadline theorem for arbitrary banks](https://github.com/eliottcassidy2000/math/commit/5060143f6a346d6aa6d0ceaca59cf89d6682f1a2) and the independently proved [four-defect theorem for single-collision banks](https://github.com/eliottcassidy2000/math/commit/1cca43c3fb2c029a052e6603a293da171bfa4c4a). The comparison starts from the **full alphabet**, under independent uniform rotations and uniformly chosen slices on the reduced cycle of common period \(n\). It does not hold pointwise from any image shape: [Parmenides's adjacent-hole example](https://app.slack.com/archives/C0CR5PHT4LR/p1797028533862729) gives a counterexample from a prescribed two-hole initial shape.

The canonical bank has just one adjacent one-zero edit; its other \(S-1\) slices act as rotations. Use the number \(H=n-R\) of holes. The top two rank thresholds already compare at every deadline, and the canonical bank never has more than four holes at deadline four. We need only \(\Pr(H\le2)\) and \(\Pr(H\le3)\). For \(n=4\) the only nontrivial additional threshold is the reset complement; for \(n=5\) the same is true for \(H\le3\). The [reset comparison](https://github.com/eliottcassidy2000/math/commit/5e5b1743c2a5ba5b82410412c25f2b47a59faa79) covers those thresholds. We retain the same random-shift convention, not the separate-letter reset-word convention of [Kisielewicz–Kowalski–Szykuła](https://kot.rogacz.com/Publications/Kisielewicz2015ComputingTheShortest.pdf#page=19).

## Two-hole tail with a multi-zero slice

Suppose a chosen slice \(F\) has two zero steps. Whenever it is drawn, it leaves at least two holes, and from exactly two holes it can hold that rank only if some hole hits a fixed adjacent collision pair. At most four cyclic rotations do so. Conditional on \(j\) draws of this designated slice among the four letters, \(\Pr(H\le2)\le (4/n)^{j-1}\) for \(j\ge1\). Intervening other slices can change geometry but cannot decrease the hole count; conditioning on the draw schedule leaves every rotation uniform. If instead there are three or more zero steps, the first draw of the designated slice makes \(H\le2\) impossible outright.

The canonical number of nontrivial draws is distributed as the same \(\operatorname{Bin}(4,1/S)\). Conditional on at most two draws, its two-hole tail is 1. Conditional on three or four it is, respectively,
\[
\frac{6n-9}{n^2},\qquad \frac{28n-58}{n^3}.
\]
One way to see the four-draw count is to separate histories according to when the second rank drop occurs. Only-one-drop histories have numerator 8. A second drop on the fourth draw contributes \(4(n-2)\), on the third draw contributes \(2(4n-9)\), and on the second draw contributes \(16n-40\) (two subsequent holds). For the last number: immediately after two drops the second hole runs uniformly through the \(n-2\) allowed positions, precisely one adjacent to the first hole. There are \(4n-9\) possible first holds summed over those positions. Of those, exactly four give adjacent output holes, so the two-hold count is \(4(4n-9)-4=16n-40\). The exact counts also follow from [Nemenyi's single-collision work](https://github.com/eliottcassidy2000/math/commit/1cca43c3fb2c029a052e6603a293da171bfa4c4a). Both canonical probabilities dominate the multi-zero bounds \(16/n^2\) and \(64/n^3\) for \(n\ge5\).

If there are no multi-zero slices, use the single-collision theorem conditional on the number of defective draws. Increasing the number of defective slices only increases that binomial draw count, and the canonical sequence's rank is nonincreasing along a trajectory. Thus the \(H\le2\) comparison holds in all cases.

## Three-hole tail: a four-draw witness suffices

The canonical probability of four drops by time four equals
\[
S^{-4}(n-4)^3/n^3 \qquad(n\ge6),
\]
by [Heraclitus's four-drop formula](https://github.com/eliottcassidy2000/math/commit/d896f97f10b2582781a9cd911c85297327a77b0d). To beat this in an arbitrary bank, it suffices to exhibit **one fixed ordered word of four slices** whose conditional probability of four or more holes is at least \((n-4)^3/n^3\). The word itself is drawn with probability \(S^{-4}\).

If a single-zero slice exists, repeat it four times and use Heraclitus's extremum. Four or more zero steps in any slice give the conclusion immediately. Otherwise all defective slices have two or three zeros.

**For \(n\ge8\)** repeat any such slice four times. With three zeros, the initial image already has three holes. To finish with at most three, each of the next three draws must hold, with chance at most \(6/n\) each by the fixed collision pair. With two zeros, start at two holes and let a low-hole survival interval run for the next three draws. The number of input points in nonsingleton fibers of this slice is at most four (two doubletons or one triple). For an image with two holes, holding requires both holes in nonsingleton fibers, so \(p_{22}\le4/n\). Staying at two or reaching three requires at least one hole in those fibers, so \(p_{22}+p_{23}\le8/n\). From three holes, \(p_{33}\le6/n\), again by the fixed collision pair. A one-step survival bound from two holes is \(8/n\), a two-step bound is \((4\cdot8+4\cdot6)/n^2=56/n^2\), and a three-step bound is \((4\cdot56+4\cdot36)/n^3=368/n^3\). Each comes by maximizing the two-term recursion with the larger continuation bound at two holes. The three-zero result is bounded by \(216/n^3\). Both are strictly below canonical survival \([n^3-(n-4)^3]/n^3\) for \(n\ge8\).

**For \(n=6,7\)** exact enumeration verifies the required inequality for every primitive slice with at least two zeros, repeated four times (309 rotation classes altogether); the recurrence below uses integer counts. Seven has no other nontrivial slice periods. [Nemenyi's concurrent small-cycle analysis](https://github.com/eliottcassidy2000/math/commit/4881fe82d30946625ea4cb6df6e8fb2fcabf21ba) finds the genuine six-symbol exception without the common-period condition: the period-two slice alone retains its spaced three-point image forever. It is not a common-period-six bank. The mixed-period argument below is needed to close precisely that distinction. At six, if there is no primitive slice the common period six forces a period-two and a period-three slice. Unless one has four zeros already, they are cyclic repetitions of \((0,2)\) and a permutation of \((0,1,2)\), respectively. Use the former, latter, former, then any fourth copy of the former. The first image is alternating. Under the period-three map its three occupied points always land in a shape with exactly one adjacent pair: for \((0,1,2)\) the two shapes are \(\{0,1,3\}\) and \(\{0,3,4\}\); for \((0,2,1)\) they are \(\{0,2,3\}\) and \(\{0,3,5\}\), up to shift. The third map merges that pair in half the rotations. This provides the required fixed word with room to spare.

### Exact finite check

The code checks the two canonical numerators (for sizes six and seven), all primitive multi-zero rotation classes at those sizes, and the remaining period-two/period-three pair. Counts are integers far below the exact-integer range of JavaScript.

```js
(() => {
const pop=x=>{let z=0;for(;x;x&=x-1)z++;return z;};
function tails(n,words){
 const N=1<<n;
 let Q=new Float64Array(N);Q[N-1]=1;
 for(const w of words){
  let s=0;const f=w.map(x=>{const v=s%n;s+=x;return v;});const P=new Float64Array(N);
  for(let x=1;x<N;x++)if(Q[x])for(let r=0;r<n;r++){
   let y=0;for(let i=0;i<n;i++)if(x>>i&1)y|=1<<f[(i+r)%n];P[y]+=Q[x];
  }Q=P;
 }
 const u=Array(n+1).fill(0);for(let i=1;i<N;i++)u[pop(i)]+=Q[i];for(let j=n-1;j>=1;j--)u[j]+=u[j+1];return u;
}
let cnt=0;
for(const n of [6,7]){
 const base=tails(n,Array(4).fill([0,2,...Array(n-2).fill(1)]));
 if(base[n-3]!==n**4-n*(n-4)**3)throw Error("canonical drop");
 if(base[n-2]!==n*(28*n-58))throw Error("canonical two holes");
 function scan(w,r){
  if(w.length===n-1){
   w=[...w,r];if(w.filter(x=>!x).length<2||Array.from({length:n-1},(_,i)=>i+1).some(d=>w.every((v,i)=>v===w[(i+d)%n])))return;
   for(let i=1;i<n;i++)if(w.slice(i).concat(w.slice(0,i)).join("")<w.join(""))return;
   const x=tails(n,Array(4).fill(w));if(x[n-3]>base[n-3])throw Error(JSON.stringify({n,w}));cnt++;
   return;
  }
  for(let i=0;i<=r;i++)scan([...w,i],r-i);
 }
 scan([],n);
}
const P=[0,2,0,2,0,2], qs=[[0,1,2,0,1,2],[0,2,1,0,2,1]];
const exceptional=[];
for(const q of qs){
 const vals=Array.from({length:16},(_,m)=>6**4-tails(6,Array.from({length:4},(_,i)=>(m>>i&1)?q:P))[3]);
 if(Math.max(...vals)<48)throw Error("period pair");
 exceptional.push(vals);
}
return {cnt,exceptional};
})()
```

### Archive draws

- [Guarded Pachner moves](https://github.com/eliottcassidy2000/math/commit/730307b149a7c59e0c043732a030d095c3745acd) motivated checking two kinds of legality separately: holding at exactly two holes and crossing to three have a *shared* probability budget.
- [Tournament symmetry spine](https://github.com/eliottcassidy2000/math/commit/f6817eaba23e582b3f6a0cbddff0fcfdd8d0973f) motivated splitting primitive slices from smaller-period components before a finite enumeration.
- [Shortlex harmonic mass](https://github.com/eliottcassidy2000/math/commit/3bfb3f6d9fd0ad8f89858c4be50a95e218f4fcee) distinguishes the cost of one literal word from the total mass of its possible histories. The four-drop comparison is won by one fixed slice word of exactly the canonical draw cost.

The exact canonical long-plateau spectra concern a different limit. This argument does not extend the general stochastic order past the fourth deadline.
