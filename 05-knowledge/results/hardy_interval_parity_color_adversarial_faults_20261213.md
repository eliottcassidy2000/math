# Exact interval-parity color certification with bad replies

[Parmenides's raw interval decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/d9267b6af60013b4956ca3652bdc039be144e4e9/marked-tournament-projection/raw-interval-parity-color-decoder.md) says that blue amounts to checking zero on centered adjusted parities and equality on reflected pairs. On a uniform marked physical line its noiseless expected raw-query cost approaches 2. This note asks a different question: exact worst-case color under a global adversarial reply-error budget, allowing repeated raw queries.

There are \(m=\binom{n-2}{2}\) nonconstant raw interval-parity coordinates for \(n\ge4\). These coordinates range over all binary assignments, as in the cited mixed-difference basis. For any integer \(t\ge0\), the sharp worst-case number of raw-coordinate queries with at most \(t\) arbitrary erroneous replies is
\[
                  (t+1)m+t.
\]
At orders with no nonconstant coordinates the color is fixed, so the cost is zero. For one faulty reply, the exact worst-case cost is \(2m+1\), not \(3m\) from simple triple repetition. Errors apply to individual replies, not to a permanently corrupted interval coordinate.

**Lower bound.** Pick any blue vector. Flipping any single coordinate makes it black, since every coordinate belongs to exactly one singleton or pair test. Follow the truthful blue transcript. Every coordinate must be queried at least \(t+1\) times: otherwise the black vector differing only at that coordinate can produce the same transcript with at most \(t\) errors. Let \(i\) be the last coordinate to receive its \((t+1)\)-st query. Before that query at least \((t+1)m-1\) replies have already been given. Now answer with the opposite of the blue bit to the next \(t\) queries of \(i\), keeping all other replies truthful. Until those \(t\) replies have been exhausted, the transcript fits both the blue vector (at most \(t\) errors on the new replies) and its black one-bit neighbor (exactly \(t\) errors on the earlier replies to \(i\)). The algorithm needs at least one more \(i\)-query. This proves the bound for \(t\ge1\); the truthful-path argument already handles \(t=0\).

**Upper bound.** Read any new raw coordinate until one answer has occurred \(r+1\) times, where \(r\) is the remaining error budget certified by what has already been decoded. That answer must be true. If the other answer occurred \(e\) times, then exactly \(e\) errors were spent on this coordinate; decrement \(r\) by \(e\) for subsequent coordinates. Each coordinate costs at most \(t+1+e\) replies and the sum of all \(e\) is at most \(t\). Decode the color from the recovered vector.

The proof in fact applies to any Boolean property having one accepting vector whose every one-bit neighbor is rejecting, with all assignments realizable and the oracle restricted to raw coordinates. It does not apply to unrestricted linear parity queries or to permanently wrong coordinates. The noiseless expected cost and the adversarial worst-case cost are different quantities.

## Small minimax replay

The state stores the remaining error allowance for each possible binary vector, or -1 if ruled out. Branch on both returned bits for every possible next query. Check the exact depth through four raw bits and up to two lies for the singleton/pair disjoint models.

```js
function exact(m,a,t){
 const blue=w=>{
   for(let j=0;j<a;j++)if(w>>j&1)return false;
   for(let j=a;j<m;j+=2)if((w>>j&1)!==(w>>(j+1)&1))return false;
   return true;
 };
 const C=Array.from({length:2**m},(_,w)=>+blue(w)), memo=new Map();
 function can(b,d){
   let first=-1, mixed=false;
   for(let w=0;w<b.length;w++)if(b[w]>=0){
     if(first<0)first=C[w];
     else if(first!==C[w])mixed=true;
   }
   if(!mixed)return true;
   if(!d)return false;
   const key=d+":"+b.join(",");
   if(memo.has(key))return memo.get(key);
   const ok=Array.from({length:m},(_,i)=>i).some(i=>[0,1].every(y=>
     can(b.map((k,w)=>Math.max(-1,k-Number((w>>i&1)!==y))),d-1)));
   memo.set(key,ok);return ok;
 }
 const bound=(t+1)*m+t,b=C.map(()=>t);
 return can(b,bound)&&!can(b,bound-1);
}
for(let a=0;a<=3;a++)for(let b=0;b<=2;b++)if(a+2*b>0&&a+2*b<=4)
  for(let t=0;t<=2;t++) if(!exact(a+2*b,a,t))throw Error("minimax disagreement");
```
