# At least 546 distinct additional guards for the fixed raw101 phase

The [weighted largest-guard certificate](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-raw101-weighted-capacity-dual-and-bounded-guard-panel.md) yields an unconditional **count lower bound of 546**, regardless of how large the guard primes may be. This improves 464 from unweighted counting and does not replace the separate largest-prime bound.

Use the same 3,961 sorted live holes and nonnegative integer weights in the linked certificate. They total **38,289,915**. For every prime 103 through 17,299 calculate the weight of its heaviest allowed residue class. Any p>17,299 can hit at most one live hole, because the offsets are even and their entire span is 34,598: a difference divisible by such an odd p would be at least 2p. Thus every larger prime has weight capacity at most the maximum individual weight **15,528**.

The largest 545 capacities from the finite prime list sum to **38,278,230**. The last of them is 34,609, so introducing larger primes cannot improve that sum. All 545 guards together necessarily leave a weight deficit of **11,685**. Therefore there must be at least 546. The existing 838-guard construction still gives the best known upper bound used here; no exact minimum or prime realization is claimed.

## Replay for the count certificate

Let H be the list of sorted live offsets, X the marked offsets, and w the linked certificate's vector (arrays in the same order). The following uses only exact integer arithmetic.

```js
function check(X,H,w){
 if(H.length!==3961 || w.length!==H.length || w.some(x=>!Number.isInteger(x)||x<0))
  throw Error("input");
 const sum=w.reduce((x,y)=>x+y,0), caps=[];
 for(let p=103;p<=17299;p+=2){
  let prime=true;for(let d=3;d*d<=p;d+=2)if(p%d===0){prime=false;break;}
  if(!prime)continue;
  const ban=new Uint8Array(p), wt=new Int32Array(p);
  for(const d of X)ban[d%p]=1;
  for(let i=0;i<H.length;i++){const r=H[i]%p;if(!ban[r])wt[r]+=w[i];}
  caps.push(Math.max(...wt));
 }
 caps.sort((a,b)=>b-a);
 const top=caps.slice(0,545).reduce((a,b)=>a+b,0);
 if(sum!==38289915||top!==38278230||caps[544]!==34609|| Math.max(...w)!==15528)
  throw Error("capacity");
 return sum-top;
}
```

The same linear functional now pays for two different restrictions: a ceiling uses the sum over a fixed initial prime interval, whereas a count budget uses a sum of the largest capacities over *any* prime inventory. Primes beyond the finite range are rigorously dominated rather than omitted by an arbitrary search bound.
