# The gap-768 Mondrian Pell orbit has a unique full 29-adic deletion address

The [valuation-one calculation](https://github.com/eliottcassidy2000/each-problem/commit/05714a1f4de40fc294454135c29c5828618a4ef7) reads the first stage deletion mod 29. In the same forward orbit (x_j,y_j)=T^j(87,136), there is a unique 29-adic stage η such that for every integer j≥0,
`v₂₉(x_j)=1+v₂₉(j−η)`,
with the usual infinite valuation if the difference is zero. The second coordinate remains a unit. The residues η mod 29^k for k=1,…,8 are
`7, 210, 6097, 176820, 5127787, 148705830, 4312469077, 125061603240`.

Consequently requesting exact v₂₉(x_j)=r≥1 retains **28 stage classes mod 29^r**, all within one class mod 29^(r−1), and excludes the unique finer lift. If L=4log ε is the basic asymptotic log-budget spacing of this orbit, the marked orbit has 27 gaps of length 29^(r−1)L and one of twice that length. Its limiting mean wait on log budget is
`(31/58)·29^(r−1)L`.
This is a one-orbit result, not the global marked optimum. Requiring the *square multiplier* to have exact valuation 2r is equivalent.

## Lifting the marked address

Let T=[[R,275S],[672S,R]] with R=202119548401 and S=470172621. Modulo 29², T≡I+29M and M applied to the seed has first coordinate 12 mod 29. In particular every orbit point has x divisible by 29 and y≡136 mod 29. By binomial expansion, for every k≥0 and integer t,
`T^(29^k t)≡ I+29^(k+1)tM (mod 29^(k+2))`.
For nonnegative t this follows by successively taking 29th powers and then tth powers; invertibility gives the same formula for negative t. Hence changing the stage by t·29^k changes x/29 at precision 29^(k+1) by 12t·29^k. Each zero residue has exactly one finer zero lift, starting with η≡7 mod 29. This proves the valuation identity and the nested register. Stage residues at exact valuation r come from the one coarser class minus the one finer deletion. Their cyclic spacings give the stated log-budget law by integrating the predecessor tail over one period, just as in the first-level result.

## Integer replay
```js
const p=29n,R=202119548401n,S=470172621n;
function coords(j,M){
 let a=R%M,b=S%M,x=87n,y=136n;
 while(j){if(j&1n)[x,y]=[(a*x+275n*b*y)%M,(672n*b*x+a*y)%M];
  [a,b]=[(a*a+184800n*b*b)%M,2n*a*b%M];j>>=1n;}
 return [x,y];
}
let j=0n;const table=[];
for(let k=0n;k<8n;k++){
 const h=p**k,M=p**(k+2n),hits=[];
 for(let i=0n;i<p;i++)if(coords(j+i*h,M)[0]===0n)hits.push(j+i*h);
 if(hits.length!==1)throw Error("nonunique lift");
 j=hits[0];table.push(String(j));
}
if(table.join()!=="7,210,6097,176820,5127787,148705830,4312469077,125061603240")throw Error("marked address");
```
