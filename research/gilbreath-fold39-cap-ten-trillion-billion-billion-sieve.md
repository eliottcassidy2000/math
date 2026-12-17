# Cap-ten fold-39 run length 22 excluded through starts at 10^24

The [previous finite exclusion](https://github.com/eliottcassidy2000/math/blob/c4479baab812cd066ba9685a854276f3af92110d/research/gilbreath-fold39-cap-ten-extremizers-no-occurrence-below-1e21.md) extends from 10^21 to **10^24**. If all full gaps in the support are at most ten, then a constant-parity run at fold 39 starting at a prime up to that height has length at most **21**. This says nothing about larger starts, larger gaps, or the unrestricted Gilbreath conjecture.

The [exact shape catalogue](https://github.com/eliottcassidy2000/math/blob/ca02729c83340fa2316625d1dd378fb0843365bb/research/gilbreath-cap-ten-uniform-fold39-sharp-admissible-parity-run-22.md) reduces the claim to 42 tapes, each with 62 marked sites. Lift every allowed residue to the wheel through 59. Filter the progression index for each higher prime, dropping a progression as soon as its filtered list is empty. The exact counts are:

| Last prime applied | Start/tape pairs |
|---:|---:|
|59|396,251,938|
|61|92,623,226|
|109|2,423|
|151|56|
|167|16|
|179|4|
|197|2|
|223|2|
|227|0|

The two final pairs share one start, 318341165551734859350953. Both place a marked site at full offset 86, and that site is exactly 227 × 1402383989214691010357. The two tapes differ near their right ends, but the final exclusion lies on their common initial part. No test of the intervening unmarked sites is needed. Every sieved marked site with start above 997 is greater than the sieve prime, so a hit is a genuine composite. The finite small-start check through 997 and its cap-ten barrier at 1009 are unchanged from the previous note.

## Replay

Append this to the exact shape replay. The arrays keep only progression indices still live. Integer CRT phases are BigInt; the progression indices are much smaller and the products used for their modular tests are exact ordinary integers.

```js
const out=(()=>{
const ps=[];for(let p=3;p<=227;p+=2)if(ps.every(q=>q*q>p||p%q))ps.push(p);
const X=10n**24n;let raw=0,first=0, surv=[], counts=[],last=[];
for(const {word} of good.yes){
  const a=[0];for(const c of word)a.push(a.at(-1)+2*Number(c));
  let M=2n,R=[1n];const tests=[];
  for(const p of ps){
    const B=BigInt(p),ok=new Uint8Array(p);ok.fill(1);
    for(const x of a)ok[(p-x%p)%p]=0;
    if(p<=59){
      const V=[],d=Number(M%B);
      const holes=[];for(let h=0;h<p;h++)if(ok[h])holes.push(h);
      let inv=1;while(d*inv%p!==1)inv++;
      for(const r of R){const h=Number(r%B);
        for(const x of holes)V.push(r+BigInt((x-h+p)*inv%p)*M);}
      R=V;M*=B;
    }else tests.push([p,B,ok]);
  }
  for(const r of R){
    if(r>X)continue;const N=Number((X-r)/M);raw+=N+1;
    const [p,B,ok]=tests[0],h=Number(r%B),d=Number(M%B);
    const T=[];let w=h;for(let k=0;k<=N;k++,w=(w+d)%p)if(ok[w])T.push(k);
    first+=T.length;
    for(let j=1;j<tests.length&&T.length;j++){
      const [p,B,ok]=tests[j],h=Number(r%B),d=Number(M%B);let z=0;
      for(const k of T)if(ok[(h+k*d)%p])T[z++]=k;else if(p===227){
const n=r+BigInt(k)*M;
last.push({start:String(n),word,marks:a.filter(x=>(n+BigInt(x))%B===0n)});}
      T.length=z;counts[j]=(counts[j]??0)+z;
    }
    for(const k of T)surv.push([String(r+BigInt(k)*M),word]);
  }
}
return {raw,first,stage:counts.map((v,i)=>[ps.filter(p=>p>59)[i],v]).filter(v=>v[1]>0).slice(-20),surv,last};
})();
if(out.raw!==396251938||out.first!==92623226||out.surv.length!==0||
   JSON.stringify(out.stage.at(-1))!=="[223,2]"||out.last.length!==2||
   out.last.some(x=>x.start!=="318341165551734859350953"||x.marks.join()!=="86"))
  throw Error("sieve or shared final obstruction");
```
