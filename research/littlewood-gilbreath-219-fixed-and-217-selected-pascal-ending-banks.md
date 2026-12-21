# Fixed 219-ending and selected 217-ending Gilbreath banks

These are right-edge cooling certificates for the first million genuine consecutive-prime half-gaps, conditional on the finite row caps. They improve the contiguous 221-ending bank in the [cap-two handoff](https://github.com/eliottcassidy2000/math/blob/c391276b9a148f8a2c66727678c9d2063afc2f11/research/fermat-gilbreath-cap-two-223-ending-hybrid.md) by reusing the [Pascal down-set idea](https://github.com/eliottcassidy2000/math/blob/6537c92266c925ee951bf1a0ad6d105ed333c4f4/research/gilbreath-sparse-shell-height-reset-and-downset-lane-certificate-million.md) across the height prefix and late reports rather than buying a separate decimated bank. Compare the finite-verification setting of [Odlyzko](https://experts.umn.edu/en/publications/iterated-absolute-values-of-differences-of-consecutive-primes/).

Number primes from p[0]=3. At endpoint j the incoming raw half-gap uses p[j+1] and p[j]. Let b[j]=(p[j]-1)/2 mod 2. A named old driver at depth m-1 has parity equal to the XOR of b[j-u] over submasks u of m. If a set I of offsets is closed under submasks, the physical prime labels at I give every corresponding named report. Nothing about a driver is inferred by counting that label twice.

With the same cap profile through row 143 and old row 144 capped by 2, let H[j] be the independent-lift upper bound at incoming depth 144. Computing it uses offsets 0 through 144 and the entering label p[j+1]. At least max(1,H[j]-1) observed ones from named orders m>=145 suffice. The first observed odd driver is 1, with a strict 1 in its row-144 cone. Every later cone includes that strict cell, so its driver is binary. Before the first selected odd, heights are at most max(2,H[j]); thereafter, each selected one decreases the upper bound by one until {0,1} is absorbing. Skipping drivers cannot invalidate this bound.

## Fixed bank

Read the entering label and offsets 0 through 210, plus {256,257,264,265,288,384,385}. This is a down-set: the extra offsets are the 256-bit plus a set of low submasks, all of which are already in the contiguous prefix, together with their needed 256-side submasks. The cost is 219 distinct labels. The exact finite replay works on j>=385 through j=1,048,575. The sparse suffix offsets are fixed, independent of the endpoint's data. This is not a global optimality claim.

## Selected bank

Read the entering label and offsets 0 through 212 first. Exactly 18 endpoints j>=256 fail the initial count; their deficits are at most 3. An endpoint-specific certificate just names the additional slots below. Every addition is closed under submasks relative to the prefix and every new report is odd. The worst cost is 217 labels; selecting the slots from only the prefix was not established. At any listed deficit-three endpoint, fewer than three new labels cannot recover three additional individually named independent reports: the Pascal matrix is invertible lower triangular with one pivot per offset. The statement does not rule out cheaper tests of a joint count without recovering the reports.

| Endpoint index j | Floor deficit | Add these offsets |
| ---: | ---: | --- |
| 88042 | 1 | 224 |
| 95151 | 3 | 213, 216, 217 |
| 133763 | 1 | 214 |
| 255881 | 3 | 214, 216, 218 |
| 318223 | 1 | 224 |
| 361634 | 1 | 213 |
| 435092 | 2 | 224, 226 |
| 481263 | 3 | 213, 216, 218 |
| 552394 | 1 | 213 |
| 557623 | 2 | 224, 228 |
| 634883 | 1 | 213 |
| 647121 | 1 | 213 |
| 656840 | 3 | 224, 225, 226 |
| 818488 | 1 | 213 |
| 842367 | 2 | 213, 214 |
| 868528 | 1 | 256 |
| 940137 | 2 | 213, 256 |
| 967020 | 1 | 213 |

## Exact replay

Use the sieve and independent-height-box code in the cap-two handoff above through the line immediately before `let out=[]`. Then build packed derivative rows, advancing `A(j) <- A(j) XOR A(j-1)` synchronously (descending packed words). The generated count below verifies the two inequalities without a heuristic search. Alternatively, for the few sparse checks direct submask XOR gives exactly the same bits.

```js
const rows=[], tape=new Uint32Array(N>>>5);
for(let j=0;j<N;j++)if((p[j]>>1)&1)tape[j>>>5]|=1<<(j&31);
for(let m=0;m<=385;m++){
 if(m>=145)rows[m]=tape.slice();
 for(let w=tape.length-1;w>=0;w--)tape[w]^=(tape[w]<<1)|(w?tape[w-1]>>>31:0);
}
const bit=(j,m)=>rows[m][j>>>5]>>>(j&31)&1;
const fixed=[256,257,264,265,288,384,385];
const exception=new Map([[88042,[224]],[95151,[213,216,217]],[133763,[214]],[255881,[214,216,218]],[318223,[224]],[361634,[213]],[435092,[224,226]],[481263,[213,216,218]],[552394,[213]],[557623,[224,228]],[634883,[213]],[647121,[213]],[656840,[224,225,226]],[818488,[213]],[842367,[213,214]],[868528,[256]],[940137,[213,256]],[967020,[213]]]);
function checkIdeal(k,extra){
 for(const m of extra)for(let u=m;u>k;u=(u-1)&m)
  if(!extra.includes(u))throw Error("missing submask "+u);
}
checkIdeal(210,fixed);
for(const extra of exception.values())checkIdeal(212,extra);
let failures=0,maxDeficit=0;
for(let j=256;j<N;j++){
 let n=0;for(let m=145;m<=210;m++)n+=bit(j,m);
 const goal=Math.max(1,hi[j]-1);
 if(j>=385&&n+fixed.reduce((v,m)=>v+bit(j,m),0)<goal)throw Error("fixed "+j);
 n+=bit(j,211)+bit(j,212);
 const d=Math.max(0,goal-n), extra=exception.get(j)||[];
 if(d){failures++;maxDeficit=Math.max(d,maxDeficit);}
 if(extra.length!==d||extra.some(m=>!bit(j,m)))throw Error("selected "+j);
}
if(failures!==18||maxDeficit!==3)throw Error("summary");
```

Early endpoints are outside this check. The integer caps are supplied finite facts, not deducted from the read count. The result does not constrain infinitely many prime windows or solve Gilbreath's conjecture.
