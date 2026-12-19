# Even both upper bit planes cannot correct a fresh lie after one wrong sign

For width seven, cap 14, at most two ordinary gaps above 8, trust the parity tape but not span, and allow a single wrong direction report. In the [truthful fresh-read model](https://github.com/eliottcassidy2000/math/blob/c913b106d2a64ff5a5abecd35767b3a19218b19d/research/gilbreath-width-seven-one-wrong-sign-sharp-boundary-bit.md), a single third-bit location saves the audit. If a further fresh answer can be wrong, **even allowing every second and third bit is insufficient**. This is sharp as a distance obstruction on actual consecutive primes; not just a truncation effect.

Use starts 95701 and 1570871 and half-gap words
```
3323435
1323435
```
respectively. These have positive first-hot labels none and depth one. Their complete direction logs differ in exactly two coordinates, the first comparison at depth zero and at depth one, so one report can use one direction from each and be valid with a single wrong sign in either world. Their top parity is identical, hence their entire parity cones agree by Pascal XOR. The only integer heights differing in their full cones are (depth,column)=(0,0),(1,0), changing respectively 3→1 and 0→2. At each of those locations only the second bit differs; at **every third-bit location** their values coincide. In fact this pair's entire height cones differ in just those two binary coordinates.

With just two distinct informative reads, one lie suffices to mimic either word: answer the first differing read as one word and the second as the other. This holds even with feedback or when arbitrary other upper-bit positions are available. The two words' half-spans differ by two, so a suitable truthful span mark can still break this ambiguity. The obstruction is for a span-free bank of distinct bit locations, not for arbitrary queries of the input or a counterexample to Gilbreath.

```js
const words=[[3,3,2,3,4,3,5],[1,3,2,3,4,3,5]], starts=[95701,1570871];
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
const F=words.map((w,i)=>{
 let p=starts[i],P=new Set([p]);for(const a of w){p+=2*a;P.add(p);}
 for(let n=starts[i];n<=p;n++)if(prime(n)!==P.has(n))throw n;
 let a=w,rows=[],sign=[],depth=0,hot=0;
 while(a.length){rows.push(a);if(depth&&!hot&&a[0]>1)hot=depth;const d=a.slice(1).map((x,i)=>x-a[i]);sign.push(...d.map(Math.sign));a=d.map(Math.abs);depth++;}
 return {rows,sign,hot};
});
const dif=[];
for(let d=0;d<7;d++)for(let j=0;j<F[0].rows[d].length;j++)
 if(F[0].rows[d][j]!==F[1].rows[d][j])dif.push([d,j,F[0].rows[d][j],F[1].rows[d][j]]);
if(JSON.stringify(dif)!=="[[0,0,3,1],[1,0,0,2]]"||F.map(x=>x.hot).join()!=="0,1"||
 F[0].sign.map((x,i)=>x===F[1].sign[i]?-1:i).filter(x=>x>=0).join()!=="0,6")throw F;
```
