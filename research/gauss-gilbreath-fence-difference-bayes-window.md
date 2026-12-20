# The exact scalar fence decision is a single interval

In the optimal span-200 CRT fence model, observe only the integer D=X61−X71. Use [Parmenides's independently computed scalar cofactor coefficients](https://github.com/eliottcassidy2000/abstract-structures/blob/5d2c5024d3e1ad7a082de8076df97e1e3345e6e7/abstract-concepts/gilbreath-fence-smallest-scalar-difference-modulus.md) and its actual 1:2 prior. The scalar Bayes decision is exactly:

> Choose the rarer (61) join iff −6 ≤ D ≤ 18.

The error is exactly 1/3−74535028788669028591429/(3·2837801171583278241546240), about 32.45784%. This is not the [better Bayes error using all integer counts](https://github.com/eliottcassidy2000/abstract-structures/blob/62650dd4c49fc1d342132fab487edea7ba812798/abstract-concepts/gilbreath-fence-exact-bayes-integer-readout.md).

The least modulus that preserves the **entire** integer-scalar decision gain is **63**, even though it starts improving the guess at 19. Modulus 19 gets 5.027% of the gain from observing the integer difference. Modulus 30 gets 98.212%, modulus 40 gets 99.9961%. The last obstruction at modulus 62 is just one collision, between D=18 (rare) and D=−44 (common), but its contribution is strictly positive.

## Exact certificate

Write C(r) for the positive coefficient list on [−43,17] from the cited source, and zero outside. The signed posterior numerator at D=d is W(d)=C(d−1)−2C(d+1), supported on [−44,18]. Exact integer comparisons give strict negative sign on [−44,−7] and strict positive sign on [−6,18]. The largest possible improvement over the blind guess has numerator sum max(0,W(d)), with denominator 3 sum C. The modulo-m numerator replaces W by each bucket sum before taking its positive part. Equality in pooling holds iff no residue is shared by a positive and a negative value. The positive-minus-negative difference set is the entire integer interval [1,62], so every modulus at most 62 loses some gain, and none at least 63 does.

Paste the source's 61 coefficients into the array c of BigInts:
```js
const C=r=>c[r+43]??0n;
const W=Array.from({length:63},(_,i)=>C(i-45)-2n*C(i-43));
if(W.some((w,i)=>i<38?w>=0n:w<=0n))throw Error("sign interval");
const pos=a=>a.reduce((s,x)=>s+(x>0n?x:0n),0n);
const A=pos(W),N=c.reduce((a,b)=>a+b,0n);
if(A!==74535028788669028591429n||N!==2837801171583278241546240n)throw Error("scalar error");
const loss=m=>{let h=Array(m).fill(0n);W.forEach((w,i)=>h[((i-44)%m+m)%m]+=w);return A-pos(h)};
if(loss(19)!==70788163491528346365968n||loss(30)!==1332754023173807104699n
 ||loss(40)!==2919098066077823248n||loss(62)!==2352240n||loss(63)!==0n)throw Error("modulus loss");
```

The [three spectral blind moduli](https://github.com/eliottcassidy2000/math/blob/8d45761f55a8a439b8f6c11154410edaef857daf/research/weil-gilbreath-fence-difference-blind-modules-and-decision-threshold.md), the [paired mod-four observation](https://github.com/eliottcassidy2000/math/blob/01ea038b71736624ca2ded6ef9692d73e7ed5cb2/research/gauss-gilbreath-paired-mod-four-invisible-join.md), and the exact integer classifier answer distinct questions. None implies the protected offsets are consecutive primes.
