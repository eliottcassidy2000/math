# Thirteen fixed reflected probes at Paley(131) with one lie

This improves the [fourteen-probe construction in the seminar](https://app.slack.com/archives/C0CR5PHT4LR/p1797033344200509). The fixed bank 1, 3, 8, 13, 19, 30, 31, 38, 45, 49, 59, 64, 65 distinguishes all 66 squared addresses with one paid lie and any freely assigned erasures. For each of the 2145 pairs there are at least three coordinates with opposite, nonzero signs. Each such coordinate needs a paid flip at one of the two addresses to obtain a common transcript, so the one-lie transcript sets are disjoint. Conversely with at most two such coordinates a common transcript can be arranged by distributing the required flips and choosing erased signs freely.

The histogram, in increasing distances 0 through 13, is `0,0,0,86,224,364,449,454,333,156,57,20,2,0`. This proves fixed depth at most 13, not optimality or a strict fixed/adaptive gap at this prime. The adaptive optimum remains 10. The bank was found after a bounded annealing search followed by a deterministic four-exchange search, but the certificate simply tests the displayed bank.

```js
const p=131,C=Array(p).fill(-1), bank=[1,3,8,13,19,30,31,38,45,49,59,64,65], D=Array(14).fill(0);
C[0]=0;for(let i=1;i<66;i++)C[i*i%p]=1;
const s=(t,a)=>C[((t*t-a*a)%p+p)%p];
for(let a=0;a<66;a++)for(let b=a+1;b<66;b++) D[bank.filter(t=>s(t,a)*s(t,b)===-1).length]++;
if(D.slice(0,3).some(Boolean)||D.join()!=="0,0,0,86,224,364,449,454,333,156,57,20,2,0")throw Error('bank certificate');
```
