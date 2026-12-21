# The short raw 101-site tape: pre-covered gaps and guard budget

Use the [global least-drift 101-site word](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-ultimate-four-wheel-global-minimum-drifts-fixed-root-lifts.md) at drift 173 and span 34,598. Separate the mandatory 101 prime forms from the 17,199 omitted even offsets in its full interval. The marked-form wheel through 101 automatically kills most of those omitted sites: the previously listed root phase leaves 4,028 live; the root phase **97663574040015669970749265011246482921** modulo 232862364358497360900063316880507363070 leaves **3,961**. Thus only those 3,961 sites need guards outside the base wheel in this certificate, rather than all 17,199. This is a sufficient count, not an optimum; individual guards may also cover more than one omitted site.

There are exactly **15969639628800** odd starting phases preserving the 101 marks modulo this wheel. Their mean live-hole count is exactly 64212040848741984/15969639628800 = 4020.88227. To compute it without listing the phases: for each omitted offset d, let W_p be the safe start residues for the marked offsets. The number of compatible phases leaving d alive is the product of |W_p| minus 1 if −d mod p is in W_p, with no subtraction otherwise. Sum over d. If a deterministic nonincreasing-mean certificate is desired, pick each local phase to minimize this conditional expectation with remaining primes unresolved; this yields 3,963. A subsequent coordinate-descent pass is not required for that upper bound.

```js
const a=Array.from("20130200130203103120200131221120230121100221133231120203203120220100100223120121121200201100121120201",Number);
const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101],R=[2,1,5,1,6,6,12,1,9,8,4,12,40,24,40,56,45,1,54,32,9,35,31,50,26];
const X=a.map((x,i)=>2*(173*i+x-a[0]));
const H=Array.from({length:X.at(-1)/2+1},(_,i)=>2*i).filter(d=>!X.includes(d));
const W=P.map(p=>Array.from({length:p},(_,r)=>r).filter(r=>X.every(d=>(r+d)%p!==0)));
const volume=W.reduce((z,w)=>z*BigInt(w.length),1n);
const numerator=H.reduce((z,d)=>z+W.reduce((v,w,i)=>v*BigInt(w.length-
 +(w.includes((P[i]-d%P[i])%P[i]))),1n),0n);
if(!R.every((r,i)=>W[i].includes(r)))throw Error("marked form");
if(H.filter(d=>P.every((p,i)=>(R[i]+d)%p!==0)).length!==3961)throw Error("guard budget");
if(volume!==15969639628800n||numerator!==64212040848741984n)throw Error("mean");
```

As usual, assign distinct primes larger than the span to any remaining holes; CRT preserves marked admissibility. Dickson is then sufficient for consecutive-prime realization. This does not prove Dickson, observe a prime run, or address Gilbreath's leading wall.
