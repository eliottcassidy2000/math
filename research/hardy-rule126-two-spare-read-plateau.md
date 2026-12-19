# A second spare read does not improve the limiting Rule 126 envelope

In the [one-spare minimax problem](https://github.com/eliottcassidy2000/math/blob/70872446d564dcce500d27fd0cb4dfcd59f2093f/research/rule126-optimal-one-spare-read-all-outliers.md), adding the first spare read improves the leading constant. Adding a **second** spare does not. With e fixed, at budget 2e+5 the minimum limiting cost is still r^(2e−2)G(2,3,8), and every minimizing bank is an optimal one-spare bank plus one arbitrary distinct read. This addresses the limiting weighted error envelope only, not actual errors or all finite-depth optimizers.

For a bank B and five common reads S, the limiting cost is max_S min_{T⊂S, |T|=3} G(T), with

    G(T) = sum_{x in T} r^x / product_{y in T, y≠x} |x−y|.

The shared-five-set formula is the same dual Lagrange argument as for the shared four-set. Adding a new read to an optimal one-spare bank gives an upper bound of its previous cost, because every five-set still contains four old reads.

## Seven reads

Assume the minimum offset is zero. Through largest offset 13, the exact rational comparison below checks all 1,716 seven-read banks. Exactly 33 win, namely those containing one of the six one-spare optima. In every winner there is a five-set with the same strict active interpolation triple (2,3,8); all other five-sets have that triple or a cheaper one. For a losing bank there is a five-set with all ten triples more expensive. The comparison enclosures use 1.63203<r<1.63205.

For largest offset s≥14, remove that oldest read and take a worst four-set of the remaining six reads. Its minimum triple costs at least the one-spare optimum G(2,3,8), with equality only at a known six-read optimum. Put s back into the set. Any triple containing it costs at least r^s/s², since the two relevant spacings are at most s. This already exceeds G(2,3,8) at 14 and increases thereafter. Hence the larger bank can win only if its six-read tail after deleting s was optimal. The upper bound shows that every such extension does win.

## More outliers

For a bank of n>7 reads with five-common-set objective, remove the smallest offset and subtract the new minimum a from the remaining offsets. The worst-five-set cost is at least r^a times the (n−1)-read optimum. Since a≥1, iteration gives r^(n−7) times the seven-read optimum. This is attained by adding one arbitrary read to an optimal one-spare bank from the cited theorem. Equality forces every stripped gap to be one, and the translated terminal seven-set must itself be optimal. Equivalently all optima include the consecutive prefix and one shifted six-read seed from the one-spare theorem. With n=2e+5 the exponent shift is 2e−2.

```js
console.log((() => {
const C=(a,k)=>k===0?[[]]:a.flatMap((x,i)=>C(a.slice(i+1),k-1).map(z=>[x,...z]));
const lo=163203n,hi=163205n,D=100000n;
function G(a,R){let n=0n,d=1n;for(let x of a){let u=R**BigInt(x),v=D**BigInt(x);
 for(const y of a)if(x!==y)v*=BigInt(Math.abs(y-x));n=n*v+u*d;d*=v}return [n,d]}
const gt=([a,b],[c,d])=>a*d>c*b;
const T=[2,3,8],key=T.join(),low=G(T,lo),up=G(T,hi);
const seeds=[[5,8],[6,8],[7,8],[8,9],[8,10],[8,11]].map(a=>[0,1,2,3,...a]);
const all=Array.from({length:13},(_,i)=>i+1), small=new Map();
for(const t of C([0,...all],3))small.set(t.join(),[G(t,lo),G(t,hi)]);
let wins=0,loss=0;
for(const x of C(all,6)){
 const B=[0,...x],win=seeds.some(s=>s.every(t=>B.includes(t)));let witness=false;
 for(const a of C(B,5)){
  const triples=C(a,3).map(t=>t.join());
  if(win){if(!triples.some(k=>k===key||gt(low,small.get(k)[1])))throw Error('upper');
    if(triples.includes(key)&&triples.every(k=>k===key||gt(small.get(k)[0],up)))witness=true;
  }else if(triples.every(k=>gt(small.get(k)[0],up)))witness=true;
 }
 if(!witness)throw Error(B);
 if(win)wins++;else loss++;
}
if(wins!==33||loss!==1683||!gt([lo**14n,D**14n*196n],up))throw Error('totals');
return {wins,loss};
})());
```

This is interpolation of a public Rule 126 control statistic under an explicit envelope, not a bound on the Rule 30 prize sequence.
