# Two weight certificates together exclude 547 raw101 guards

For the same fixed 3,961-hole phase, the guard-count interval improves from 547–817 to **548–817**. No new optimization over individual holes is required. Add the two integral vectors already published for [the 547-count bound](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-raw101-weighted-crt-price-and-joint-guard-frontier.md) and [the fine CRT price](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-raw101-three-for-two-repairs-and-fine-crt-price.md), respectively the arrays of 3,961 sorted live-hole weights summing to 37,815,764 and 37,793,571. Weight demand becomes 75,609,335.

The largest 547 safe-prime capacities for the summed vector total **75,585,923**. The 547th largest is **66,651**. A prime above 17,299 covers at most one hole, whose largest possible fused weight is **30,805**. Such primes cannot appear among the 547 largest capacities. Thus even the best 547 classes counted with multiplicities leave a deficit of **23,412**.

Why the sum strengthens the certificates: for a prime p, the joint best safe class has weight at most the sum of the individual best weights, and can be strictly smaller when the two maxima favor different residues. Adding vectors *before* maximizing captures that conflict. This is the same distinction as keeping a joint owner register instead of summing marginal maxima.

```js
// X: marked offsets; H: sorted live offsets; f,g: the two linked integer vectors.
function check(X,H,f,g){
 const w=f.map((x,i)=>x+g[i]), demand=w.reduce((s,x)=>s+x,0), C=[];
 if(H.length!==3961||f.length!==3961||g.length!==3961||w.some(x=>!Number.isInteger(x)||x<0))throw Error("weights");
 for(let p=103;p<=17299;p+=2){
  let prime=true;for(let q=3;q*q<=p;q+=2)if(p%q===0){prime=false;break;}
  if(!prime)continue;
  const deny=new Uint8Array(p), score=new Int32Array(p);
  for(const d of X)deny[d%p]=1;
  for(let i=0;i<H.length;i++){const r=H[i]%p;if(!deny[r])score[r]+=w[i];}
  C.push(Math.max(...score));
 }
 C.sort((a,b)=>b-a);
 const supply=C.slice(0,547).reduce((a,b)=>a+b,0);
 if(demand!==75609335||supply!==75585923||C[546]!==66651||Math.max(...w)!==30805)
  throw Error("certificate");
 return demand-supply;
}
```

This improves the necessary count at unrestricted ceiling; the stronger prior necessary count 549 at ceiling 4,201 still applies. Neither count optimality nor prime realization follows.
