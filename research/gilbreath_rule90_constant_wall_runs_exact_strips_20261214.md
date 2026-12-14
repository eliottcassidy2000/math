# Rule 90 selects exact strip tests for both colors of the Gilbreath wall

An exact reduction and a prime-prefix replay, **not** an infinite prime proof. Read alongside the [ordered sibling budget](https://github.com/eliottcassidy2000/abstract-structures/blob/d326a42a28101cfa687ecb8b177b8125ced825f2/cards/marked-ray-escape/gilbreath-boundary-residue-rise-budget.md), [sparse hot forest](https://github.com/eliottcassidy2000/math/blob/deed8da8fa3749c5ccc99f135d5a49d6a13c9785/research/gilbreath_sparse_hot_provenance_forest_20261214.md), and [admissible low-orange square-tail countermodel](https://github.com/eliottcassidy2000/math/blob/c7f94757721ca6c9eab182649994db79dc93187d/research/weil_gilbreath_admissible_persistent_low_orange_square_tail_20261214.md). The original Gilbreath claim asks that the anchored wall of the normalized half-gap triangle from prime 3 be binary. Here A_d(i) is the entry at depth d, position i; write w_d=A_d(0) mod 2. The top half-gap parities determine w by binary Pascal, equivalently Rule 90 in tilted coordinates. The two strips below specify what integer data still has to be obtained.

## Zero run: a flat odd strip, or an exactly located failure

Suppose w_d=1 and w_(d+1),...,w_(d+r)=0 for r≥1. Put B_i=A_d(i) for 0≤i≤r. Every B_i is odd. Indeed the triangular Pascal transform of the bits of B has first coordinate 1 and the rest 0; the all-one strip gives these outputs, and the transform is triangular with diagonal one. This works as stated whenever only a finite prefix of a run is available.

All r wall values in the zero run are actually zero **iff B is constant**. If j≥1 is the first mismatch B_j≠B_0, the first nonzero wall value is A_(d+j)(0)=|B_j−B_0|≥2, and all earlier values in the run are zero. The prefix B_0,...,B_(j−1) becomes identically zero after one differencing, so the single mismatch marches left through zeros. Equality, not a prior upper bound on the strip values, is the exact condition. This does not clear the neighboring odd anchor A_d(0) if that anchor is itself already hot.

For each even-wall apex in the run, every positive larger-parent route pays an odd sibling precisely at the transition from layer d to d+1, and there are no odd sibling payments later. All cells of the cone slice at depth d are odd and all at depth d+1 or deeper are even. The timing is independent of which larger-parent route is chosen. Equivalently, the highest nonzero linear difference row of the cone's top parity tape is at d: inverse Pascal on the cone gives the all-one last nonzero row, not only a last nonzero wall bit. One can repeat the forced-layer test on the halved even slice for subsequent bits. The second test needs genuine integer or higher-precision information, not another reading of the original Rule 90 diagram.

## One run: a shorter, halved wall test

Suppose w_d,w_(d+1),...,w_(d+r) are all one, starting at any one bit. The inverse Pascal strip is now (1,0,...,0) in parity. Let U=A_d(0) and C_i=A_d(i+1)/2 for 0≤i<r. Off the left position the next r rows are exactly twice the differences of C. Thus the left heights obey
```
V_0 = U
V_(j+1) = |V_j - 2 D^j(C)_0|    (0 ≤ j < r).
```
If U=1, the run is good iff all r wall reads of C are binary. The first bad read c≥2 makes exactly the corresponding next odd apex 2c−1. If U>1 the run already fails at its first point. This uses no sign assumption on the odd/evens comparison. Do not replace that shorter wall condition by requiring all entries in C to be small: C=(0,1,2) already has a binary wall.

Together these give an exact run-by-run certificate. An initial zero run starting at depth zero, if present, simply asks that its entire starting strip be zero. The anchored prime tape begins at odd height one, so it has no such initial exception. The recipe is not a complexity bound for *obtaining* the strips: some or all of their true integer values can still be expensive. For actual primes the open step is a prime-side proof of strip flatness and of the shorter odd-run tests for every run, not a conjecture that the observed longest run is universally bounded.

## Replay

Direct positive-integer differencing verified both identities on all 87,380 tapes of lengths 1–8 over {0,1,2,3}, checking every eligible start and maximal clipped run. On the consecutive primes from 3 through 249,989 (sieving through 250,000), there are 22,042 half-gaps. The 11,033 zero bits are in 5,400 runs. The exact zero certificates use a total of 11,033 comparisons to their strip anchors; expanding each separate above-strip triangle would involve 22,365 update sites counting repetitions across cones within a run. This comparison count excludes the cost of obtaining the strips or reading Rule 90. The longest zero run has length 13 (two occurrences); the first starts just after depth 2,876. Every tested strip is flat at height one.

```js

function sieve(N){const c=new Uint8Array(N+1),p=[];for(let q=2;q<=N;q++)if(!c[q]){if(q>2)p.push(q);for(let j=q*q;j<=N;j+=q)c[j]=1;}return p;}
const P=sieve(250000),g=P.slice(1).map((p,i)=>(p-P[i])/2);
let a=g.slice(),start=-1,run=0,topRun=[0,0],energy=0,runs=0,zeros=0,phase=[],hist={},checks=0; 
function end(){if(!run)return;runs++;hist[run]=(hist[run]??0)+1;if(run>topRun[1])topRun=[start,run];if(run>=phase.length || phase.slice(0,run+1).some(x=>x!==phase[0]))throw ["strip", start, run,phase];checks+=run;energy+=(run+1)*run/2;run=0;}
for(let k=0;a.length;k++){
 if(a[0]&1){end();start=k;phase=a.slice(0,128);}
 else{if(a[0]!==0)throw ["wall",k,a[0]];run++;zeros++;}
 let b=new Array(a.length-1);for(let i=0;i<b.length;i++)b[i]=Math.abs(a[i+1]-a[i]);a=b;
}
end();
console.log({p:P.at(-1),n:g.length,start,topRun,zeros,runs,hist,checks,energy,primes:P.slice(topRun[0],topRun[0]+topRun[1]+2).filter((_,i,L)=>i===0||i===L.length-1)});
```
