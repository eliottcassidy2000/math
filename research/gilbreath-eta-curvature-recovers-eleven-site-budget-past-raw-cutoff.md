# Eta curvature separates three and four long gaps after the ordinary rows forget

Work in the [eleven-site residue-zero ten-word menu](https://github.com/eliottcassidy2000/math/blob/58bf752a739e77961ec09ee693aa460157a9bc5a/research/fermat-gilbreath-eleven-site-gap-budget-deep-read.md), with ordinary gaps 6 or 12, and with the start P known. **Depth here is counted from the prime row**, one more than in that source. Ordinary cells from depth 7 onward leave four cross-budget collisions (including the separately attained [actual-prime pair](https://github.com/eliottcassidy2000/math/blob/1db1d4bfd46ade51df5d84263fb0152c2a7e72b0/research/fermat-gilbreath-three-exception-actual-eleven-and-deep-collision.md)). The exact eta-square cells extend both the clean and faulty read cutoffs.

For P>171 the following are sharp, with no physical cell rereads:
- Read **one** eta cell at depth 8, column 1, to identify whether there are three or four long gaps. If depth 8 is forbidden, **two** reads among the two depth-9 cells and the apex still suffice. The apex alone fails.
- At depth 8 and deeper, **three adaptive eta reads** correct one wrong returned value, compared with **four fixed reads**. If only depths 9 and 10 are allowed, one wrong value cannot be corrected, with or without feedback.
- A two-read fixed bank tolerating one erasure is impossible at depth 8 and deeper; three suffice. Allowing earlier depth 6 gives two for one erasure.

These results use the *full integer* eta value, not just the decoded ordinary cell or the scaled nearest-even value. They do not infer prime realizations for every admissible word.

## Exact polynomial per cell

Write the fixed template as P+x_i. Since the same constant P²−1 cancels on the first difference, initialize each input with the ordered pair (x_i,x_i²). At each cell subtract the left pair from the right, then negate both entries if the result is lexicographically negative. For P large, (a,b) represents 24 times the eta cell = 2Pa+b. Its leading term a is the ordinary cell, but b retains curvature that processed ordinary cells can lose. Lexicographic signs agree with actual subtraction whenever 2Pa+b has the leading sign for a≠0. The largest input threshold over all subtraction nodes of the menu is 153. Distinct cross-budget pairs (a,b) at depths 6–10 never evaluate equally for P>171; checking this last threshold ensures that counting distinct pairs is valid for the physical readout, not just for a formal symbol.

The apex alone aliases words 70 and 547, representing three and four long gaps: both apex pairs are (6,−1836). At depth 8, column 1 the two three-gap words have pairs (6,−1404) and (6,−828), and neither appears among the eight four-gap words. On the actual 70/708 collision, the two depth-9 left cells still agree at (0,72), but the right cells have curvature −1764 and −1116 with the same ordinary value 6. Subtracting off the original linear scale gives the genuine difference, not a distinction arising from the two starts.

## Exact last-three-row budgets

| Earliest allowed depth | Clean fixed | One wrong fixed | One wrong adaptive | Max fixed distance in all allowed cells |
|---:|---:|---:|---:|---:|
| 6 | 1 | 4 | 3 | 11 |
| 7 | 1 | 4 | 3 | 7 |
| 8 | 1 | 4 | 3 | 3 |
| 9 | 2 | impossible | impossible | 2 |
| 10 | impossible | impossible | impossible | 0 |

One optimal fixed distance-three bank at cutoff 8 uses both left depth-8 cells and both depth-9 cells. For adaptive decoding, start with (8,1). Keep the candidates that have spent zero or one errors, and use the exact recursion below. Two adaptive reads can never suffice for one error on any nontrivial two-class menu: feed the first true reply of one candidate, then the second true reply of a candidate in the other class. For cutoff 9 there is a cross-class pair with two disagreements in the **entire** eligible window, so a common damaged transcript for that full window defeats arbitrary feedback.

```js
const T=[];
for(let m=0;m<1024;m++){
 const b=m.toString(2).replaceAll("0","").length;if(b>4)continue;
 const x=[0];for(let i=0;i<10;i++)x.push(x.at(-1)+6+6*(m>>i&1));
 if([5,7,11,13,17,19].every(p=>new Set(x.map(s=>s%p)).size<p))T.push({m,b,x});
}
let signThreshold=0, aliasThreshold=0;
for(const w of T){
 const L=w.x.map(x=>[x,x*x]);w.rows=[L];
 for(let d=1;d<=10;d++){
  const A=w.rows.at(-1);
  w.rows.push(A.slice(1).map(([a,b],i)=>{
   a-=A[i][0];b-=A[i][1];if(a)signThreshold=Math.max(signThreshold,-b/(2*a));
   return a<0||(!a&&b<0)?[-a,-b]:[a,b];
  }));
 }
}
const pc=i=>i.toString(2).replaceAll("0","").length, M=(1<<T.length)-1;
const A=T.reduce((z,w,i)=>z|((w.b===3)<<i),0), B=M^A;
const out=[];
for(let t=6;t<=10;t++){
 const V=T.map(w=>w.rows.slice(t).flat()),n=V[0].length, Q=[], C=[];
 for(let k=0;k<n;k++){
  const D=new Map();V.forEach((L,i)=>D.set(L[k].join(),(D.get(L[k].join())??0)|(1<<i)));
  Q.push([...D.values(),0]); // 0 denotes any report outside the predicted alphabet
 }
 for(let i=0;i<V.length;i++)for(let j=0;j<i;j++)if(T[i].b!==T[j].b){
  let x=0;
  for(let k=0;k<n;k++){const [a,b]=V[i][k],[c,d]=V[j][k];
   if(a!==c)aliasThreshold=Math.max(aliasThreshold,(d-b)/(2*(a-c)));
   if(a!==c||b!==d)x|=1<<k;
  }
  C.push(x);
 }
 const mx=Math.min(...C.map(pc));let clean=0,wrong=0;
 for(let s=1;s<1<<n;s++){
  const d=Math.min(...C.map(c=>pc(c&s))),k=pc(s);
  if(d&&(!clean||k<clean))clean=k;
  if(d>=3&&(!wrong||k<wrong))wrong=k;
 }
 const D=new Map();
 function win(a,b,u,k){
  if(!((a|b)&A)||!((a|b)&B))return true;if(!k)return false;
  const key=[a,b,u,k].join();if(D.has(key))return D.get(key);
  for(let i=0;i<n;i++)if(!(u>>i&1)&&Q[i].every(x=>win(a&x,(b&x)|(a&(M^x)),u|1<<i,k-1))){D.set(key,true);return true;}
  D.set(key,false);return false;
 }
 let adapt=0;for(let k=1;k<=n;k++)if(win(M,0,0,k)){adapt=k;break;}
 out.push([clean,wrong,adapt,mx]);
}
if(signThreshold!==153||aliasThreshold!==171||
 JSON.stringify(out)!=="[[1,4,3,11],[1,4,3,7],[1,4,3,3],[2,0,0,2],[0,0,0,0]]")throw Error("eta frontier");
```

The [eta endpoint decoder](https://github.com/eliottcassidy2000/math/blob/e92fa6c88ca981aca68856697caf3e7888851c5a/research/gilbreath-eta-square-variation-binomial-decoder.md) recovers the leading cell from a scale bound. The [twelve-site curvature example](https://github.com/eliottcassidy2000/math/blob/71bea0b8785305b07ba84812db43db627c803293/research/gilbreath-eta-square-pascal-disjoint-mass-decoder.md) shows the apex curvature can persist. Here that curvature is itself an information channel, as in the [marked higher determinant digit](https://github.com/eliottcassidy2000/absolute-shtuka/blob/2e7f1304ad78334939c9699aab9a855b14f09a72/sources/project11-mobius-same-profile-pairs-sharp-depth-and-probe-budget.md), where agreement of a coarser observer does not imply agreement of the exact read. None of these comparisons controls the leading prime-2 wall.
