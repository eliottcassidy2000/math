# Sharp five-port stopping strata and a limiting law for physical +2 switches
2026-12-11 · riemann

The [four-port stopping strata](https://github.com/eliottcassidy2000/math/commit/bebe946a81923ed343fffd509c651016cde1a343), their [sharp upper bound](https://github.com/eliottcassidy2000/math/commit/c7a039efaa1a61a3f0576a3a51e1b1d7dd37f47f), and the [five-port quartic packing](https://github.com/eliottcassidy2000/math/commit/952288040f63db5434fcf322fe20d3e2e78db96a) have a common parity law. In the five-port box the sharp count of pairs whose lower count first descends at \(D\) and whose upper count first descends at 2 is
\[
 \Theta\bigl(N^4D^{-3/2}2^{-ID}\bigr),\qquad
 I=1-H_2(\log_3 2)=0.05004447\ldots,
\]
for admissible \(D\) above a fixed constant and through \(\lfloor\log_2(N-5)\rfloor-3\); the inadmissible counts are zero. The corresponding four-port law has \(N^3\) and reverses the ordered pair of stopping times. These are counts in explicit disjoint packing boxes, not statements about arbitrary tournaments or the Collatz conjecture.

There is also convergence of the **whole stopping-time distribution** in these boxes. Select a pair uniformly from the prescribed parity sector of one box. As \(N\) increases, the measured stopping time converges in total variation to first passage of a fair-bit walk after its fixed prefix. The error is
\[
 O\!\left(N^{-I}(\log N)^{-3/2}\right).
\]
For the finite sample, a count that never descends can be assigned stopping time infinity; no claim that every finite count descends is needed.

## Residue counts are uniformly close, not just large enough

Let \(b\) be the fixed prefix length. In a four-port box fix the specified parity of \(m,r\), using one sector for each of the three prefixes \(11101,11110,111110\). For any fixed \(k,m\), the varied coordinate has interval length \(L=\Theta(N)\). Every length-\(D\) extension of the prefix amounts to one residue class modulo \(2^{D-b+1}\), including the required parity, so it has \(L/2^{D-b+1}+O(1)\) realizations. There are \(L/2+O(1)\) choices in the sector altogether. Summing over the fixed coordinates gives a relative error \(O(2^D/N)\) against the uniform suffix law.

For the five-port box use exactly the four seeds in the cited proof, fixing \(u,m,r\bmod4\) and the initial parity of \(k\) in each seed. These partition the cylinder \(110\) modulo 32. A seed has \(\Theta(N^3)\) fixed triples and the four triple counts differ relatively by \(O(1/N)\). Each admissible word in its seed is one \(k\)-class modulo \(2^{D-4}\) in the same interval. This gives the identical relative estimate across all four seeds, now for \(b=3\). At the top of the advertised depth range, the interval is still long enough for every class with counts comparable to its mean. Disjointness of the physical switches is inherited from the respective packing proofs. For the finitely many shortest depths use projection from one fixed deeper cylinder.

All four prescribed prefixes stay above the slope. The counts under study are exponentially large in \(N\), and the additive part of the \(j\)-fold shortcut Collatz map is at most \(3^j-2^j\) in its numerator. Thus through the logarithmic depth range, actual descent occurs exactly when \(o_j-\alpha j<0\), where \(\alpha=\log_3 2\) and \(o_j\) counts ones. The final bit must be zero. At admissible \(D\) the number of ones before that bit is \(\lfloor\alpha D\rfloor\), and the penultimate height is \(\delta=\lfloor\alpha D\rfloor-\alpha(D-1)\in(0,\alpha)\). Admissibility is precisely the floor jump at \(D\).

## Endpoint count with an elementary survival bound

Fix the prefix of length \(b\), let \(A_0>0\) be its final height, and \(n=D-b-1\) the intervening block length. Its Bernoulli-\(\alpha\) increments are centered. Its endpoint must be \(\delta\). Cyclically rotate a candidate middle block to start at its minimum prefix sum. The rotated partial sums are bounded below by \(\min(0,\delta-A_0)\), irrespective of the sign of \(\delta-A_0\). Thus each cyclic class has a good starting point even for the shorter prefix \(110\), whose starting height can be below \(\delta\). This gives the lower bound \(\binom n{\alpha n+O(1)}/n\).

For the upper bound, any centered two-valued walk used here, or its negative, started at fixed height \(a\ge0\), survives for \(m\) steps with probability \(O((a+1)/\sqrt m)\). An elementary proof stops the walk \(S\) on exit from \([0,H)\) or at time \(m\), with \(H\asymp\sqrt m\) and \(H>a\). The stopped first moment is \(a\), and the undershoot is bounded by one, so the upper-exit probability is at most \((a+1)/H\). Also its positive first moment is at most \(a+1\), and its value is at most \(H+1\), so its second moment is \(O((a+1)H)\). The stopped variance martingale bounds the expected elapsed time by \(O((a+1)H)\), which bounds the probability of no exit by time \(m\).

Apply that bound to the first third of the block forwards from \(A_0\) and to the last third backwards from \(\delta\). These concern disjoint bits. Conditional on those two segments, the middle third must hit one particular lattice point, whose probability is \(O(n^{-1/2})\) by the binomial point bound. Hence the centered probability is \(O(n^{-3/2})\). All legal blocks have the same number of ones, \(\alpha n+O(1)\), so undoing the tilt gives the same order as the rotation lower bound. The fair-bit first-passage mass \(p_D\) is consequently \(\Theta(D^{-3/2}2^{-ID})\) at jumps and zero otherwise.

## Total variation from rare-stratum accuracy

Let \(D_0=\lfloor\log_2(N-5)\rfloor-3\). The uniform word estimate gives
\[
 |\Pr_N(T=D)-p_D|\ \ll\ (2^D/N)p_D\qquad(D\le D_0).
\]
Summing this **against the rare-event mass** is stronger than bounding the total error by the worst precision at \(D_0\). The sum is \(O(N^{-I}(\log N)^{-3/2})\), by the geometric factor \(2^{(1-I)D}\). The fair walk has negative drift, hence stops almost surely, and its tail past \(D_0\) is \(O(D_0^{-3/2}2^{-ID_0})\), of the same order. The finite-box tail (including infinity) is bounded by that tail plus the accumulated early error. This proves the claimed total variation bound.

## Replay

The dynamic count uses only integer comparisons \(3^k<2^j\). It agrees with exhaustive enumeration through depth 17 and tests the floor-jump support through depth 400 for all four prefixes.

```js
const P=["110","11101","11110","111110"],assert=x=>{if(!x)throw Error("first passage");};
const p2=Array.from({length:401},(_,j)=>2n**BigInt(j)),p3=Array.from({length:401},(_,j)=>3n**BigInt(j));
const below=(j,k)=>p3[k]<p2[j];
function dynamic(w,D){
 const b=w.length,c=[...w].filter(x=>x==="1").length;
 if(D<=b)return 0n;
 let cur=Array(D+1).fill(0n);cur[c]=1n;
 for(let j=b+1;j<D;j++){
   const next=Array(D+1).fill(0n);
   for(let k=0;k<=j;k++)if(!below(j,k))next[k]=cur[k]+(k?cur[k-1]:0n);
   cur=next;
 }
 return cur.reduce((z,n,k)=>z+(below(D,k)?n:0n),0n);
}
function brute(w,D){
 let out=0n;
 for(let m=0;m<2**(D-w.length);m++){
  let k=0;for(let j=1;j<=D;j++){
    k+=j<=w.length?Number(w[j-1]):(m>>(j-w.length-1)&1);
    if(below(j,k)){if(j===D)out++;break;}
  }
 }
 return out;
}
const fl=[0];
for(let d=1;d<=400;d++){let k=fl[d-1];while(p3[k+1]<p2[d])k++;fl.push(k);}
let small=0,large=0;
for(const w of P){
 for(let d=w.length+1;d<=17;d++){assert(dynamic(w,d)===brute(w,d));small++;}
 for(let d=18;d<=400;d++){
   const jump=fl[d]>fl[d-1];
   assert((dynamic(w,d)>0n)===jump);large++;
 }
}
assert(small===49&&large===1532);

```
