# Twenty-two simultaneous carry thresholds, uniformly at every height

The [height census by vertex-disjoint paths](https://github.com/eliottcassidy2000/math/blob/da3510ca4e76322c00df9807a302f35449d01506/research/hadamard-marked-permutation-tower-full-height-enumerator.md) gives a min-plus recursion for the first possible coexistence of k live carries. It extends the [ten-founder result](https://github.com/eliottcassidy2000/math/blob/fd40c5644578f5a4bcc4b5bfe852891c0da9b733/research/cauchy-marked-tower-three-to-ten-live-founders.md) to k≤22. For any h≥2, the exact respective budgets are the following numbers times 2^(h−1):
    
    2,7,14,23,33,44,57,71,86,101,118,136,155,175,195,216,237,259,282,307,332,358.

For the min-plus recursion, normalize away 2^(h−1). Combining independent components uses min-plus convolution, and taking a witness costs its first produced type's weight rw. No higher coordinate matters for further possibilities outside the path. Subtrees with the same root weight have identical costs, so we memoize only this weight. We may discard any source whose cheapest outgoing witness costs more than the whole normalized cap B.

The cutoff in *height* is rigorous too. With cap B, every eligible source weighs at most B/2 and so lies at depth ≤floor(log₂(B/2)). Two witness rays can intersect only if one source is on the other, and that obstruction must already be visible in the first 1+floor(log₂(B/2)) vertices of both rays. With B=358, computing h=10 already sees every possible obstruction forever. At h=2 and h=10 we get the identical list; increasing h can only remove feasible families, so it is exact also between them and above them. A feasible family sets all other multiplicities to zero; the total cost is exactly the sum of prescribed masses. This does not certify that the eventual tower height is exactly h, only that these k named carries reach round h.

```js

function mins(h,U,K){
 const memo=new Map(),o=[0,...Array(K).fill(Infinity)];
 const conv=(a,b)=>a.map((_,i)=>Math.min(...a.slice(0,i+1).map((x,j)=>x+b[i-j])));
 function F(w){
  if(2*w>U)return o;if(memo.has(w))return memo.get(w);
  let base=o;for(let r=2;r*w<=U;r++)base=conv(base,F(r*w));
  const D=base.slice();
  for(let r=2;r*w<=U;r++){
   let cur=w,X=o,next=r;
   for(let j=0;j<h;j++){
    for(let s=2;s*cur<=U;s++)if(j===h-1||s!==next)X=conv(X,F(s*cur));
    if(j<h-1){cur*=next;next=2;}
   }
   for(let i=1;i<=K;i++)D[i]=Math.min(D[i],X[i-1]+r*w);
  }
  return memo.set(w,D),D;
 }
 return F(1);
}

const a=mins(2,358,22),b=mins(10,358,22);
if(String(a)!==String(b)||String(a)!=="0,2,7,14,23,33,44,57,71,86,101,118,136,155,175,195,216,237,259,282,307,332,358")throw Error("thresholds");
```
