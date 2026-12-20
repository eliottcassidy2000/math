# The fence difference first retains its full decision at modulus 63

For the [span-200 scalar fence decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/5d2c5024d3e1ad7a082de8076df97e1e3345e6e7/abstract-concepts/gilbreath-fence-smallest-scalar-difference-modulus.md), observe only D=X61−X71. The rarer hidden join adds +1 to integer noise with masses C(r), and the commoner adds −1, with prior weights 1:2. The exact integer rule is **choose the rarer join iff D≥−6**. Its optimal error is **2763266142794609212954811/8513403514749834724638720**, about 32.4578312071%. The smallest modulus that preserves this error is **63**; the first that improves at all over blind guessing is 19.

Write W(d)=C(d−1)−2C(d+1). The pinned integer coefficients give W<0 at every integer in [−44,−7], and W>0 at every integer in [−6,18]. One can verify every sign directly, or check strict log-concavity of C and the two signs at the cut. For unrestricted D, the benefit over always guessing the commoner join is the sum of positive W divided by 3 times the total of C. For a modulus, first sum the signed weights within residue classes, then take the positive part. Equality holds iff no residue mixes strict signs. The two decision intervals are adjacent, and their positive-minus-negative differences are exactly 1 through 62. This proves a strict loss at every smaller modulus. A single comparison suffices for the integer decision; the threshold 63 is specific to modular readout.

| Fraction of the full scalar benefit retained | First modulus |
|---:|---:|
| 50% | 22 |
| 90% | 27 |
| 99% | 32 |
| 99.9% | 36 |
| 100% | 63 |

At modulus 62 only the endpoints −44 and 18 collide across the decision threshold. The exact additional error is 2352240/8513403514749834724638720, about 2.76×10⁻¹⁹. This is the scalar difference; the [whole integer ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/62650dd4c49fc1d342132fab487edea7ba812798/abstract-concepts/gilbreath-fence-exact-bayes-integer-readout.md) is a richer observation with lower error. Neither result is about consecutive-prime existence.

## Replay
Supply the comma-separated coefficient list from the pinned source.
```js
function check(csv){
 const a=csv.trim().split(",").map(BigInt), C=r=>a[r+43]??0n;
 if(a.length!==61||a.some((x,i)=>i>0&&i<60&&x*x<=a[i-1]*a[i+1]))throw Error("log concavity");
 const w=Array.from({length:63},(_,i)=>C(i-45)-2n*C(i-43));
 if(w.some((x,i)=>i<38?x>=0n:x<=0n))throw Error("sign cut");
 const plus=x=>x.reduce((u,v)=>u+(v>0n?v:0n),0n), best=plus(w),vals=[0n];
 for(let m=1;m<=63;m++){
  const c=Array(m).fill(0n);
  w.forEach((x,i)=>{c[i%m]+=x;}); // a rotation of residue labels
  vals.push(plus(c));
 }
 const k=[[1n,2n],[9n,10n],[99n,100n],[999n,1000n],[1n,1n]].map(([u,v])=>vals.findIndex(x=>v*x>=u*best));
 if(k.join()!=="22,27,32,36,63"||best-vals[62]!==2352240n)throw Error("cutoffs");
 const total=a.reduce((a,b)=>a+b,0n);
 if((total-best)*8513403514749834724638720n!==2763266142794609212954811n*3n*total)throw Error("exact error");
}
```
