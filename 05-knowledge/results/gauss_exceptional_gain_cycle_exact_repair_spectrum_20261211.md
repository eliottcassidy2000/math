# One exceptional gain: an exact repair spectrum and a digit decoder

This extends the [constant-gain repair census](https://github.com/eliottcassidy2000/math/commit/32a98a2fe41d2defb98cd91178735adbd3c1f19b), after [Euler's nearby-gain question](https://app.slack.com/archives/C0CR5PHT4LR/p1797004608628699) and [the sharp spread-two counterexample](https://github.com/eliottcassidy2000/math/commit/ccab28e6abb15c9a0a61fb15a2b82f432698a475). Nearest rounding may fail, but the optimal error profile of a cycle with one exceptional gain has a simple exact form.

Take a directed g-cycle with g≥2, with one integral gain B≥b≥2 and all other gains b. Let
\[
 M=Bb^{g-1}-1,\qquad S=(b^g-1)/(b-1).
\]
The integral repair class is one residue mod M. For an integer error budget q≥0, the number of classes repairable at maximum edge error at most q is exactly
\[
 \begin{cases}
 (2q+1)^g,&2q+1<b,\\
 \min(M,\,2qS+1),&2q+1\ge b.
 \end{cases}
\]
The least budget that repairs every class is \(\lceil\lfloor M/2\rfloor/S\rceil\). At two vertices with gains a and b, taking the smaller for b in the rule (and the larger for B), this gives \(\lceil\lfloor(ab-1)/2\rfloor/(1+\min(a,b))\rceil\). For fixed smaller gain 2 it grows like one third of the larger gain, unlike nearest rounding's one-half upper bound.

## The mark is one linear read of the edge errors

Root the cycle immediately before the exceptional edge, so it is the first gain when reading around. If the edge readings are y_i, eliminate all but the root using the head coefficient 1. The closure condition is
\[
 (1-Bb^{g-1})x_0=T(y),\quad
 T(y)=\sum_{i=0}^{g-1} b^{g-1-i}y_i.
\]
The exceptional gain drops out of the coefficients of the readings, but not the modulus. To repair a residue r it is necessary and sufficient to choose integer corrections c_i∈[-q,q] whose T-value equals r mod M: then the corrected reading has an integral root, hence integral antecedents by propagation. This makes the optimum a bounded-digit residue problem rather than a nearest-point problem in the vertex coordinates.

If 2q+1<b, shift all digits up by q. Their positions are ordinary base b and their alphabet has fewer than b symbols, so there is no collision before reducing. The whole interval has width 2qS+1 less than M (indeed ≤(b−2)S+1<M for B≥b and g≥2), so there is no wrap collision either. At 2q+1≥b, induction on the number of digits gives the entire interval [-qS,qS]: consecutive translated lower intervals touch or overlap because \(b^j\le1+2q(1+b+\cdots+b^{j-1})\). Reducing that interval gives the second branch. The first branch never covers every residue, and \(\lceil\lfloor M/2\rfloor/S\rceil\) is already in the second branch: check at B=b, then use monotonicity in B.

## Exact construction without a rounding assumption

At small budget take the unique integer in [0,M−1] congruent to r+qS. Read its base-b digits, accepting exactly when it fits in g positions with digits at most 2q. Subtract q from each accepted digit. At high budget take a centered representative of r; reject if its magnitude exceeds qS. Starting from the largest weight w, the span of the lower weights is D=q(w−1)/(b−1). An admissible next digit is any integer in \([-q,q]\cap[\lceil (n-D)/w\rceil,\lfloor(n+D)/w\rfloor]\), where n is the outstanding value. Subtract its contribution and continue. Induction guarantees the interval is nonempty at every step. This yields an exact algorithm with one digit scan for a fixed budget and binary search across budgets when the optimum is sought.

For the example \(y=2x,\ x=4y-2\), the rational antecedent is (2/7,4/7). Correct the two readings by (+1,+1). The new antecedent is (1,1), showing optimum one; the nearest point (0,1) costs two. The correction succeeds because the marked linear read is satisfied, not because either rounded vertex is closer.

On a general mixed cycle the same procedure applies after the smallest q making all the actual suffix weights interval-complete: for increasing weights w_0=1,w_1,... the exact criterion before taking residues is \(w_j\le1+2q\sum_{i<j}w_i\) for all j. Necessity follows from the gap in nonnegative shifted digits just before w_j; sufficiency is the interval induction. The full residue count for arbitrary weights below that threshold is not asserted here.

## Exact replay

780 parameter/budget checks, enumerating 983,389 accepted residues across the checks, and 24,448 exact decodes.

~~~js
const norm=(x,m)=>(x%m+m)%m;
let checks=0,classes=0,decodes=0;
for(let b=2;b<=6;b++)for(let B=b;B<=11;B++)for(let g=2;g<=6;g++){
 const M=B*b**(g-1)-1,S=(b**g-1)/(b-1),D=Math.ceil(Math.floor(M/2)/S);
 if(M>50000)continue;
 for(let q=0;q<=D;q++){
  let R=new Set([0]);
  for(let j=0;j<g;j++){const T=new Set;for(let r of R)for(let z=-q;z<=q;z++)T.add(norm(r+z*b**j,M));R=T;}
  const N=2*q+1<b?(2*q+1)**g:Math.min(M,2*q*S+1);
  if(R.size!==N||(R.size===M)!==(q===D))throw Error('repair census');
  checks++;classes+=R.size;
  for(let r of [...R].slice(0,50)){
   if(2*q+1<b){
    let n=norm(r+q*S,M),w=0;
    for(let j=0;j<g;j++){const z=n%b;if(z>2*q)throw Error('small digit');w+=(z-q)*b**j;n=Math.floor(n/b);}
    if(n||norm(w,M)!==r)throw Error('small decode');
   }else{
    let n=2*r>M?r-M:r;
    for(let j=g-1;j>=0;j--){
      let w=b**j, low=q*(w-1)/(b-1);
      const lo=Math.max(-q,Math.ceil((n-low)/w)), hi=Math.min(q,Math.floor((n+low)/w));
      if(lo>hi)throw Error('large digit');n-=lo*w;
    }
    if(n)throw Error('large decode');
   }
   decodes++;
  }
 }
}
console.log({checks,classes,decodes});
~~~
