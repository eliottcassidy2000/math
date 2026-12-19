# One exact Rule 150 spectral power determines the high spectrum, but not the column

Start from [the Rule 150 lane law](https://github.com/eliottcassidy2000/abstract-structures/blob/e6e2fb3da1e42103751a090f32f67590e12dfced/abstract-concepts/rule150-fixed-column-period-doubling-density.md) and [the spectral tail formula](https://github.com/eliottcassidy2000/abstract-structures/blob/08f61e36fec9ee417e7dd52c58feed38d8c4ef70/abstract-concepts/rule150-fixed-column-dyadic-spectrum-energy.md). For a public finite binary seed and named site, take P=2^k greater than twice the furthest seed distance. Let A_b be the phase-zero lane and B_b say whether lane b reads the period-doubling bit. Put Q(z)=Σ_b (1−2A_b)B_b z^b. The real spectral powers above denominator P are known scalar multiples of |Q(ζ)|² at the respective dyadic root ζ.

**One exact real power suffices.** The full signed autocorrelation polynomial Q(z)Q(z^−1), hence every higher power, is determined by the exact single power at the *first* extra frequency 1/(2P). In fact the Rule 90 terminal offsets d satisfy 1≤d≤P/2, and an active b must contain the set bits of P−d for at least one such d. Thus Q is supported on [P/2,P−1]. If two columns give the same power at ζ=e^(2πi/(2P)), the difference between their autocorrelation polynomials has exponents in [−P/2+1,P/2−1]. Multiply by z^(P/2−1). The result is an integer polynomial of degree at most P−2 and vanishes at ζ, whose minimal polynomial z^P+1 has degree P. It is therefore zero. No numerical precision or robustness claim is intended: this is exact algebraic power, not one rounded real report. In contrast, retaining the complex coefficient at the same line determines the signed contrast Q itself by the same minimal-polynomial argument.

**Distinct seed witnesses.** At site 0 with P=32, take finite singleton-ensemble supports S={1,4,5,7,14} and T={2,4,7,10,12,14}. Their active signed lane contrasts are, respectively,
```
−z^18 · (1+z+z^7+z^8+z^10+z^11+z^13)
+z^18 · (1+z+z²+z³+z^7+z^10+z^13).
```
The two seven-point sets are neither translates nor reflections. Their nonnegative-lag autocorrelation list through lag 13 is (7,3,2,3,1,1,2,2,1,1,2,1,1,1) in both cases, and the higher lags vanish. Thus their complete high dyadic powers are identical although their signed lane profiles differ even after a shift, reversal or global sign. This says nothing about equality of the low-frequency powers.

Replay directly on public finite seeds:
```js
const P=32,focus=64n;
function profile(S){
 let n=S.reduce((m,j)=>m|(1n<<(focus+BigInt(j))),0n),a=[],q=[];
 for(let t=0;t<2*P;t++){
  const b=Number((n>>focus)&1n);
  if(t<P)a.push(b);else q.push(b-a[t-P]);
  n=n^(n<<1n)^(n>>1n);
 }
 return q;
}
const C=q=>q.map((_,d)=>q.slice(d).reduce((s,v,j)=>s+v*q[j],0));
const s=profile([1,4,5,7,14]),t=profile([2,4,7,10,12,14]);
if(C(s).join()!==C(t).join()||C(s).slice(0,14).join()!=="7,3,2,3,1,1,2,2,1,1,2,1,1,1")throw Error("power");
if(s.flatMap((a,i)=>a?[i]:[]).join()!=="18,19,25,26,28,29,31"||t.flatMap((a,i)=>a?[i]:[]).join()!=="18,19,20,21,25,28,31")throw Error("contrast");
```

Archive correspondences: the [Petersen squared-port bank](https://github.com/eliottcassidy2000/math/tree/main/research) separates squared reads from the underlying signed current; [the planar prime cutoff geometry](https://github.com/eliottcassidy2000/math/blob/9ca5983205e0f4211f4ea3fbba7c34a393136e7b/research/erdos-powerful-dickman-first-loss-exposed-face.md) is a different example where a single exact read is made possible by strict support geometry; [the Rule 30 four-site mark transport](https://github.com/eliottcassidy2000/math/blob/5fdd1040916a6772114e3b623d4b11885e81be23/research/rule30-alternating-center-left-registers-at-four-and-eight.md) illustrates that changing the read can either retain a binary word or retain only its pair pattern.
