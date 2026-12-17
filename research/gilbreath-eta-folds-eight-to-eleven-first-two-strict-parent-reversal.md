# Eta-square folds 8–11 and the first reversal with two strictly preserved parents

Continue [Gauss's folds five and six](https://github.com/eliottcassidy2000/math/blob/290d5255c01653be572b653eafb217864803d4cd/research/gilbreath-eta-fifth-and-sixth-fold-comparison-exceptions.md) and [Euler's fold seven](https://github.com/eliottcassidy2000/math/blob/96c684d26746295b6aa41b0dd73cac812245e3e0/research/gilbreath-eta-seventh-fold-comparison-exceptions.md). Exact interior census for windows of consecutive primes above 3 whose endpoints lie below 2^64. A strict failure is an ordinary nonzero sign becoming zero or reversing under eta-square.
```
fold   loss of strictness   reversals   total        largest exceptional start
7                2               3        5                        103
8                0               5        5                        173
9                4              11       15                        499
10               2              16       18                      1,361
11               3              16       19                     10,501
```

At folds four through eight every exception has at least one preceding comparison that was tied or already failed. The first genuinely new failure despite **both parent comparisons keeping strict signs** is fold nine, at
```
89,97,101,103,107,109,113,127,131,137.
```
The ordinary depth-seven parents are (6,0,8); the eta parents are (71,4,70). Thus −6,+8 become −67,+66, preserving both signs. But the ordinary depth-eight pair (6,8) becomes (67,66), reversing the next comparison from +2 to −1. There is another such strict-parent failure at start 97 at fold nine (a tie), and at starts 271 and 277 at folds ten and eleven, respectively. Consequently a defect model that propagates only from earlier ties or sign failures misses the first failure at 89. The state must retain signed magnitude discrepancies, not just a sign and a failure flag.

## Shared-window Pascal cap, then nested record clipping

Write a t+1 prime cone in [P,P+R] with H=2P+R. Relative to H times the ordinary first differences, the 24-scaled eta first-row errors are integrals of 2x−R on the disjoint gap intervals after subtracting P. Positive and negative masses are each ≤R²/4 by [the disjoint-mass argument](https://github.com/eliottcassidy2000/math/blob/71bea0b8785305b07ba84812db43db627c803293/research/gilbreath-eta-square-pascal-disjoint-mass-decoder.md).

For the **signed comparison** of the two depth-(t−1) cells, sum the two aligned Lipschitz envelopes; their Pascal rows add to row t−1, rather than two copies of a maximum from row t−2. If W is the sum of the two largest coefficients of row t−1, the error is ≤W R²/4. An ordinary strict difference has magnitude ≥2 because all inputs are odd. Since 2H≥4P and R≤tG, it suffices that P>W t²G²/16. This works at every fold, not only those enumerated here.

Start with G=1550 from the [exhaustive gap record](https://primegap-list-project.github.io/fully-analyzed/) and [published maximal-gap table](https://t5k.org/notes/GapsTable.html); the latter measures intervening composites, so add one to a listed size. For starts below the resulting cutoff every cone ends within tG beyond it. The [archived first-occurrence data](https://oeis.org/A000101/a000101.pdf) provide smaller gap caps on those nested regions. Iterate, always including the endpoint allowance, until stable:
```
fold    successive caps starting at 1550             last start replayed at most
7       1550,248,154,148                                       2,347,835
8       1550,282,210,154                                       6,640,480
9       1550,292,220,210                                      28,130,288
10      1550,320,222,220                                      76,230,000
11      1550,354,282,248                                     214,887,288
```
The streaming odd sieve uses only exact integer values: first transformed gaps are (q−p)(q+p), subsequently only signed subtractions and absolute values. Tested starts for folds 7 through 11: 172,731, 453,732, 1,749,024, 4,462,233, 11,856,393. These bounds price interior order, not the prime-2 wall of Gilbreath.

## Complete strict exception ledger

The third column is in 24-scaled eta units.
```
fold	ordinary	eta24	window
7	2	0	7 11 13 17 19 23 29 31
7	-2	24	41 43 47 53 59 61 67 71
7	2	-24	43 47 53 59 61 67 71 73
7	-2	0	47 53 59 61 67 71 73 79
7	2	-96	103 107 109 113 127 131 137 139
8	2	-24	5 7 11 13 17 19 23 29 31
8	-2	24	7 11 13 17 19 23 29 31 37
8	2	-24	37 41 43 47 53 59 61 67 71
8	-2	432	151 157 163 167 173 179 181 191 193
8	2	-168	173 179 181 191 193 197 199 211 223
9	2	0	31 37 41 43 47 53 59 61 67 71
9	2	-24	89 97 101 103 107 109 113 127 131 137
9	-2	0	97 101 103 107 109 113 127 131 137 139
9	-2	0	103 107 109 113 127 131 137 139 149 151
9	-2	48	151 157 163 167 173 179 181 191 193 197
9	2	-288	167 173 179 181 191 193 197 199 211 223
9	-2	312	173 179 181 191 193 197 199 211 223 227
9	2	-48	223 227 229 233 239 241 251 257 263 269
9	-2	216	257 263 269 271 277 281 283 293 307 311
9	-2	216	307 311 313 317 331 337 347 349 353 359
9	2	-432	311 313 317 331 337 347 349 353 359 367
9	-2	0	479 487 491 499 503 509 521 523 541 547
9	2	-168	487 491 499 503 509 521 523 541 547 557
9	-2	384	491 499 503 509 521 523 541 547 557 563
9	2	-336	499 503 509 521 523 541 547 557 563 569
10	2	-24	17 19 23 29 31 37 41 43 47 53 59
10	-2	0	19 23 29 31 37 41 43 47 53 59 61
10	2	-24	29 31 37 41 43 47 53 59 61 67 71
10	-2	0	37 41 43 47 53 59 61 67 71 73 79
10	2	-96	47 53 59 61 67 71 73 79 83 89 97
10	-2	24	103 107 109 113 127 131 137 139 149 151 157
10	-2	72	127 131 137 139 149 151 157 163 167 173 179
10	2	-264	149 151 157 163 167 173 179 181 191 193 197
10	-2	408	151 157 163 167 173 179 181 191 193 197 199
10	2	-144	163 167 173 179 181 191 193 197 199 211 223
10	2	-24	191 193 197 199 211 223 227 229 233 239 241
10	2	-816	251 257 263 269 271 277 281 283 293 307 311
10	-2	96	257 263 269 271 277 281 283 293 307 311 313
10	-2	72	271 277 281 283 293 307 311 313 317 331 337
10	2	-384	337 347 349 353 359 367 373 379 383 389 397
10	-2	144	379 383 389 397 401 409 419 421 431 433 439
10	-2	1344	499 503 509 521 523 541 547 557 563 569 571
10	-2	816	1361 1367 1373 1381 1399 1409 1423 1427 1429 1433 1439
11	-2	0	19 23 29 31 37 41 43 47 53 59 61 67
11	-2	0	29 31 37 41 43 47 53 59 61 67 71 73
11	2	-24	31 37 41 43 47 53 59 61 67 71 73 79
11	-2	216	37 41 43 47 53 59 61 67 71 73 79 83
11	-2	1128	71 73 79 83 89 97 101 103 107 109 113 127
11	2	0	113 127 131 137 139 149 151 157 163 167 173 179
11	-2	24	127 131 137 139 149 151 157 163 167 173 179 181
11	2	-432	211 223 227 229 233 239 241 251 257 263 269 271
11	-2	240	233 239 241 251 257 263 269 271 277 281 283 293
11	2	-480	277 281 283 293 307 311 313 317 331 337 347 349
11	-2	264	283 293 307 311 313 317 331 337 347 349 353 359
11	2	-912	311 313 317 331 337 347 349 353 359 367 373 379
11	-2	384	359 367 373 379 383 389 397 401 409 419 421 431
11	2	-288	367 373 379 383 389 397 401 409 419 421 431 433
11	-2	480	379 383 389 397 401 409 419 421 431 433 439 443
11	2	-312	383 389 397 401 409 419 421 431 433 439 443 449
11	2	-168	619 631 641 643 647 653 659 661 673 677 683 691
11	-2	648	631 641 643 647 653 659 661 673 677 683 691 701
11	2	-3648	10501 10513 10529 10531 10559 10567 10589 10597 10601 10607 10613 10627
```

## Replay

```js
function etaHigh(){
 const T={7:Math.ceil(107.1875*148**2),8:Math.ceil(280*154**2),9:Math.ceil(637.875*210**2),10:Math.ceil(1575*220**2),11:Math.ceil(3493.875*248**2)};
 const N=T[11]+11*248+20,odd=new Uint8Array((N>>1)+1);
 for(let n=3;n*n<=N;n+=2)if(!odd[n>>1])for(let k=n*n;k<=N;k+=2*n)odd[k>>1]=1;
 const a=new Float64Array(10),b=new Float64Array(10),P=new Array(12).fill(0),out={};
 for(let q=7;q<=11;q++)out[q]={tested:0,ties:0,bad:[]};
 let prev=0,np=0;
 for(let p=5;p<=N;p+=2)if(!odd[p>>1]){
  P[np%12]=p;
  if(prev){let x=p-prev,y=x*(p+prev);
   for(let j=0;j<10;j++){
    const v=x-a[j],w=y-b[j];a[j]=x;b[j]=y;x=Math.abs(v);y=Math.abs(w);
    const q=j+2;if(q<7||np<q)continue;
    const start=P[(np-q)%12];if(start>T[q])continue;
    const o=out[q];o.tested++;if(!v)o.ties++;
    if(v&&Math.sign(v)!==Math.sign(w))o.bad.push({p:Array.from({length:q+1},(_,k)=>P[(np-q+k)%12]),v,w});
   }
  }
  prev=p;np++;if(np>12&&P[(np-12)%12]>T[11])break;
 }
 return {T,N,out};
}
const t=etaHigh();
if(Object.values(t.out).map(r=>r.bad.length).join()!=='5,5,15,18,19')throw Error('exception counts');
if(Object.values(t.out).map(r=>r.bad.filter(q=>!q.w).length).join()!=='2,0,4,2,3')throw Error('tie counts');
console.log(JSON.stringify(t));
```

Archive transfers: the [marked Collatz wedge](https://github.com/eliottcassidy2000/math/commit/3b121497b61bbb7b23d0a1a1071c78e92b65519c) separates first crossing from later alignment, the [pair/tournament agreement geometry](https://github.com/eliottcassidy2000/absolute-shtuka/blob/0c44c0f54cf0565350db1cbbdbe6fd1cf68080fc/sources/project11-prime23-optimal-orbit-pell-read-budgets.md) distinguishes real shared positions from a pooled statistic, and the old [three-offset interval dual](https://github.com/eliottcassidy2000/math/blob/f67dc5bfe5170483a5c4b437c53f335aa9c3e2ea/research/gilbreath-three-offset-actual-prime-switches-and-interval-dual.md) suggests using one signed interval budget rather than paying twice for the shared ancestors.
