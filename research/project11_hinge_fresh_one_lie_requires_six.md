# With fresh projective covectors the five-phase hinge needs six reads for one lie

This closes the [five-versus-six gap](https://github.com/eliottcassidy2000/math/blob/26281744df08ed55bd85fc8478ec2ad8b00cf081/research/project11-hinge-fresh-one-lie-six-read-bound.md) for the actual mod-25 hinge, in the named-separation, one-reference model. The common normal value is **not** supplied. Repeating a phase with a distinct projective covector is allowed; taking a scalar multiple does not make a read fresh.

## Why five is impossible

Normalize reference replies to zero. Suppose a five-read tree works. Its first four reads on the all-reference branch must have distance at least two from every coherent input. Otherwise choose a coherent input at distance at most one from that prefix; it can answer the fifth read honestly while the reference spends at most one lie. The [tight distance-two load argument](https://github.com/eliottcassidy2000/math/blob/e38af62fa406aad9058ae5372a1a3470f9af720e/research/project11_actual_frobenius_offset_three_named_reads_20261215.md) forces one read at each of the four noncentral phases. Indeed each opposite pair needs two reads. If a pair has loads (0,2), choose a point fitting the heavy phase and a heavy phase of the other pair; it disagrees at most once. A read along the common normal cannot help: on the common affine plane it always returns reference, and one can satisfy two of the other three transverse equations. Thus all four chosen forms are transverse.

In the three-dimensional total normal space, any three of these forms must be dependent: otherwise their three affine equations have a solution fitting three out of four. They span a two-dimensional complement W to the common normal. In coordinates dual to a basis of W and the common normal, all first four calls ignore the free third coordinate. Their restrictions to the common affine plane give the four noncentral lines.

Now keep the first three replies zero. Among those three phases there is an entire opposite pair. Let P be its triple junction, which also lies on the center line. At P, the remaining queried phase among the first three and the fourth phase both have nonreference values. Give the fourth reply its nonreference value at P. This transcript is consistent with one lie on either side: the reference spends its lie at read four, and a coherent input above P spends one at the remaining phase among the first three. The coherent input's third coordinate is still free.

Whatever fresh fifth read is chosen, it can return reference on such a coherent input. If the form lies outside W, tune the free third coordinate. Inside W, all four noncentral directions have already been read at their phases; only the central direction is fresh, and P lies on that line. Thus a reference-valued fifth reply remains ambiguous. This rules out five. The [prior two-shear finisher](https://github.com/eliottcassidy2000/math/blob/26281744df08ed55bd85fc8478ec2ad8b00cf081/research/project11-hinge-fresh-one-lie-six-read-bound.md) gives six, so the gap is sharp. When the common scalar *is* supplied, five suffice as before.

## Independent finite replay

Use the normalized affine diagram y=0 with x±y=0 and x±2y=1, and an independent third coordinate z. The normalized phase menu consists of its residual form plus a·z (five choices) and z (one choice), distinct within each phase. The first 125 hypotheses are coherent first/second/third coordinates, the last is the reference; discrepancy layers are exact zero and one used lie. Quotienting out the common invisible kernel does not remove a coherent transcript.

```js
const r=(()=>{
const V=[0,1,2,3,4], mod=t=>(t+1000)%5, p=V.flatMap(x=>V.flatMap(y=>V.map(z=>[x,y,z])));const ghost=1n<<125n,all=(ghost<<1n)-1n;
const M=[];for(let i=0;i<5;i++)for(let a=0;a<6;a++){
 const m=Array(5).fill(0n);
 for(const [j,[x,y,z]] of p.entries())m[mod(a===5?z:[y,x-y,x+y,x-2*y-1,x+2*y-1][i]+a*z)]|=1n<<BigInt(j);
 m[0]|=ghost;M.push(m);
}
const C=Array.from({length:7},()=>new Map()), cnt=Array(7).fill(0);

function solve(a,b,U,d){
 const s=a|b;if(!(s&ghost)||!(s&(ghost-1n)))return true;if(!d)return false;
 const k=(a<<156n)|(b<<30n)|BigInt(U);
 if(C[d].has(k))return C[d].get(k);cnt[d]++;
 for(let m=0;m<30;m++)if(!(U>>>m&1)){
   const e=U|(1<<m), R=M[m];let ok=true;
   for(const q of R){if(!solve(a&q,(b&q)|(a&(all^q)),e,d-1)){ok=false;break}}
   if(ok){C[d].set(k,true);return true;}
 }
 C[d].set(k,false);return false;
}
return [solve(all,0n,0,5),solve(all,0n,0,6),cnt];
})();
if(r[0]||!r[1])throw Error("fresh optimum");
console.log(r);
```
