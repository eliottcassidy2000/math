# One wrong answer plus one erasure: exact small adaptive pair budgets

With a clean anchor, r unresolved labels, one wrong comparison and one known erasure, exact adaptive budgets at r=5,6,7,8 are **8,10,11,12** extra pairs. These are each exactly one more than the [already sharp one-error budget](https://github.com/eliottcassidy2000/math/blob/90510b08b74242fdc8629adf0ddb56cd81161216/research/cauchy-dark-circle-adaptive-one-error-all-sizes-ear-construction.md). At r=4 even the full pair set fails. By contrast the [fixed mixed-fault bank](https://github.com/eliottcassidy2000/math/blob/933d205e58f0295dca0db99152a974b10887ed1e/research/hardy-dark-circle-fixed-mixed-errors-erasures-sharp.md) is chosen before discovering the antipode and can require all 15 pairs on six labels other than the anchor.

**Lower bounds.** Force the first requested comparison to be erased; there is then no information about the bits, and the one-error lower bound remains. At r=4, erase an edge at one chosen vertex; moving only that vertex changes just two remaining comparison bits, so a common wrong-answer transcript exists. The same obstruction works at r=2 or 3, with at most two surviving incident edges. Distinct clean anchor distances make all sign assignments actual distinct marked circles.

**Replay.** The two hypothesis sets are those from the [no-erasure minimax](https://github.com/eliottcassidy2000/math/blob/5de49477014672ee72d40e2ded07b64dc658a27e/research/cauchy-dark-circle-adaptive-one-error-exact-small-budgets.md). Add a third branch which consumes a fresh pair and the erasure allowance, changing neither set. The standard transcript-count bound applies at any state after forcing all remaining erasures first. The following exhaustive search validates upper bounds at the lower-bound depths. Its questions are all unused pairs.

```js
function optimum(r){
  const m=1<<(r-1), all=(1n<<BigInt(m))-1n, E=[];
  for(let i=0;i<r;i++)for(let j=i+1;j<r;j++){
    let p=0n;for(let s=0;s<m;s++)if(((s>>i)^(s>>j))&1)p|=1n<<BigInt(s);
    E.push([p,all^p,1n<<BigInt(E.length)]);
  }
  const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n}, M=new Map();
  function test(a,b,u,d,eLeft){
    const c=a|b;if((c&(c-1n))===0n)return true;
    if(d<eLeft||pop(a)*(d-eLeft+1)+pop(b)>2**(d-eLeft))return false;
    const key=eLeft+"/"+d+"/"+u+"/"+a+"/"+b;
    if(M.has(key))return M.get(key);
    for(const [p,q,e] of E)if(!(u&e)){
      if(test(a&q,(b&q)|(a&p),u|e,d-1,eLeft)&&test(a&p,(b&p)|(a&q),u|e,d-1,eLeft)&&(!eLeft||test(a,b,u|e,d-1,eLeft-1))){
        M.set(key,true);return true;
      }
    }
    M.set(key,false);return false;
  }
  for(let d=0;d<=r+Math.ceil(Math.log2(r))+3;d++)if(test(all,0n,0n,d,1))return d;
}
const expected = [8,10,11,12];
for(let r=5;r<=8;r++){
  const got=optimum(r);
  if(got!==expected[r-5])throw Error([r,got]);
  console.log(r,got);
}
```

For **pure known erasures** without lies and r≥2 there is a simple all-size optimum: r−1+e extra pairs if r≥e+2, otherwise impossible. Always query an unused edge between two current connected components of the successfully read graph. As long as it is disconnected, the full cut has at least r−1 candidate edges, and queried cross-cut edges must all have been erased, so a fresh choice exists. Exactly r−1 successful edges suffice and at most e extra are lost. For the lower bound, force e initial erasures, then at least r−1 binary answers are necessary to distinguish the assignments. If e≥r−1, erase a whole vertex star. These are anchor-first adaptive budgets, after deleting the possible antipodal label that has no sign choice.
