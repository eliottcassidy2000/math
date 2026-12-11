# The first persistent five-chart span is 216, with two Pell branches

**Proved rigidity and a finite squarefree realization.** Fix the anchor magnitude \(18\). In any fixed square-root-scale offset band, sufficiently large squarefree fields with five distinct non-swap charts must have center span at least \(216\). Among such fields with span exactly \(216\), the only possible positive center gaps are \(24,32,162,216\), and their compatibility reduces to
\[
     X^2-3Y^2=-23,\qquad c=X^2-97=3Y^2-120 .
\]
There is a genuine squarefree field with these five positive primitive charts, \(D=115879010608515\). This is a new smaller-span branch than the earlier \(a=18\), span-\(2592\) example. Neither squarefree infinitude on the new branch nor a lower bound of \(216\) for every small-field exception is claimed.

## Eliminate the tighter pair by parity

Use [the fixed-anchor two-root reduction and squareclass restriction](hadamard_pollock_fixed_anchor_five_chart_ramified_phase_20261211.md). For all sufficiently large fields in the fixed band, four positive half-gaps of five charts must be two distinct pairs with product \(4\cdot18^2=1296\), one pair of squareclass one and one of squareclass three. The explicit pair lists are
\[
 \begin{array}{c|l}
  1 &(1,1296),(4,324),(9,144),(16,81)\\
  3 &(3,432),(12,108),(27,48).
 \end{array}
\]
These are exhaustive from \(uv=1296\); the repeated index \((36,36)\) cannot furnish two distinct charts. A span less than \(216\) would require precisely \((16,81)\) and \((27,48)\). Their square conditions say \(c=X^2-97=3Y^2-75\), so \(X^2-3Y^2=22\). For odd \(c\), both \(X,Y\) are even, contradicting the equation modulo \(4\). The only new eligible pair at span \(216\) is \((12,108)\), yielding the equation in the headline. Notice the obstruction uses the odd center; solving the conic alone would not justify accepting a chart.

## Exact squarefree witness at span 216

The point \((X,Y)=(4318,2493)\) gives \(c=18645027\). The four linear factors for \(3D\) are
\[
 (X-5)(X+5)(X-13)(X+13)=(19\cdot227)(3\cdot11\cdot131)(3\cdot5\cdot7\cdot41)(61\cdot71).
\]
After dividing once by 3 the remaining prime factors are distinct. The signed offsets below choose the positive exact cubic branch, not just the factor-pair locus.

| Center | Signed offset | \(b\) | \(d\) |
|---:|---:|---:|---:|
| 18645027 | -18 | 6215033 | 18644955 |
| 18645051 | -7479 | 6224989 | 18615135 |
| 18645059 | 8636 | 6203505 | 18679603 |
| 18645189 | -19431 | 6240971 | 18567465 |
| 18645243 | -22437 | 6244997 | 18555495 |

Exact replay (JavaScript):
~~~js
const X=4318n,Y=2493n,c=X*X-97n,D=(c*c-5184n)/3n;
const primes=[3n,5n,7n,11n,19n,41n,61n,71n,131n,227n];
if(X*X-3n*Y*Y!==-23n||D!==115879010608515n||
   primes.reduce((a,p)=>a*p,1n)!==D||
   primes.some(p=>{for(let k=2n;k*k<=p;k++) if(p%k===0n)return true;return false;}))
 throw Error("norm or squarefree factorization");
const shifts=[0n,24n,32n,162n,216n], offsets=[-18n,-3n*Y,2n*X,-9n*X/2n,-9n*Y];
const pairs=new Set();
for(let i=0;i<shifts.length;i++){
 const C=c+shifts[i],j=offsets[i],b=(C-4n*j)/3n,d=C+4n*j;
 const xyz=[b*(b+3n*j)**2n,d*j*j,(b+2n*j)*(b*b+b*j-5n*j*j)];
 if((C-4n*j)%3n||b*d!==D||b%2n!==1n||xyz.some(v=>v<=0n))
  throw Error("chart");
 pairs.add([b,d].sort((a,b)=>a<b?-1:a>b?1:0).join(":"));
}
if(pairs.size!==5)throw Error("swap collision");
~~~
Pell multiplication by \(7+4\sqrt3\) preserves the norm. Taking suitable multiples of any finite set of matrix orders modulo prime squares (and modulo 27 for the divided factor 3) preserves all those finite gates at the displayed seed. Thus even this tighter branch has arbitrarily large locally admissible candidates. A positive density in an unrestricted linear parameter cannot be transported to the exponentially sparse Pell parameter. The remaining test is full squarefreeness, not another finite local certificate.

## Addendum: classify the equality span for every fixed anchor

The fixed-anchor reduction also requires \(18\mid a\). Either doubled root contributes largest gap \(2v>4a\), since \(v>u\) and \(uv=4a^2\). If the span is at most 216, therefore \(a=18\) or \(36\). The \(18\) analysis above gives the first equality branch. For \(a=36\), write \((u,v)=(\kappa a_1^2,\kappa b_1^2)\) with \(a_1b_1=72/\kappa\), \(a_1<b_1\). With \(v\le108\), the only squareclass-one possibility is \((a_1,b_1)=(8,9)\) and the only squareclass-three possibility is \((4,6)\). They give exactly
\[
 c+ \{0,96,128,162,216\},\qquad
 c=X^2-145=3Y^2-156,\qquad X^2-3Y^2=-11 .
\]
Thus any fixed-anchor family of five charts inside a fixed square-root offset band must, for sufficiently large fields, have span at least 216. At equality it must lie on one of these **two** norm branches. This says nothing about a drifting anchor.

The second branch also has a squarefree positive primitive example. Start with \((4,3)\) and multiply by \((7+4\sqrt3)^6\), obtaining \((33569644,19381443)\). Then \(c=1126920998286591\) and \(D=423316978793082278519256793515\). The denominator-three product is \((X-1)(X+1)(X-17)(X+17)/3\); its four numerator factors have prime lists
\[
 (3,59,89,2131),\quad(5,17,107,3691),\quad(7,13,23,43,373),\quad(3,571,19597).
\]
After canceling one 3 all primes are distinct. For both Pell branches, the finite prime-square gates can be lifted along Pell powers, not the simultaneous gate at every prime.

Exact replay of the \(a=36\) sample:
~~~js
let X=4n,Y=3n; for(let i=0;i<6;i++)[X,Y]=[7n*X+12n*Y,4n*X+7n*Y];
const c=X*X-145n,D=(c*c-20736n)/3n;
const P=[3n,59n,89n,2131n,5n,17n,107n,3691n,7n,13n,23n,43n,373n,571n,19597n];
if(X*X-3n*Y*Y!==-11n||D!==423316978793082278519256793515n||
   P.reduce((a,p)=>a*p,1n)!==D||new Set(P).size!==P.length||
   P.some(p=>{for(let k=2n;k*k<=p;k++)if(p%k===0n)return true;return false;}))
 throw Error("norm or squarefree factorization");
const gaps=[0n,96n,128n,162n,216n], jv=[-36n,-6n*Y,-4n*X,-9n*X/2n,-9n*Y];
const pairs=new Set();
for(let i=0;i<gaps.length;i++){
 const C=c+gaps[i],j=jv[i],b=(C-4n*j)/3n,d=C+4n*j;
 if((C-4n*j)%3n||b*d!==D||b%2n!==1n||
    [b*(b+3n*j)**2n,d*j*j,(b+2n*j)*(b*b+b*j-5n*j*j)].some(v=>v<=0n))
  throw Error("chart");
 pairs.add([b,d].sort((a,b)=>a<b?-1:a>b?1:0).join(":"));
}
if(pairs.size!==5)throw Error("swap collision");
~~~
