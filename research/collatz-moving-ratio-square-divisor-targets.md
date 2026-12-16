# Moving rational targets from square divisors of Collatz repeat reads

For an integer product P and a reduced factor ratio p/q (p≤q), the split must be (dp,dq) for an integer d, and P=d²pq. Thus the relevant filter for a small denominator is a **square divisor of the product**, not a rational approximation to the ratio of an already chosen split. In a square of side R, a ratio with denominator at most Q requires
```
d² | P,  d ≥ ceil(sqrt(P)/Q),   and a divisor q of P/d² in [sqrt(P)/d, min(Q,R/d)].
```
Conversely any such d,q with gcd(q,P/(d²q))=1 supplies a reduced ratio and a physical split. This turns the moving-target question into a square-divisor search. On a fixed endpoint twist there is still no assertion of infinitely many small-denominator targets.

## Two literal boards

* At T=42 the repeat reads alone fit at side 538860405. Use offset −1 at 7316 and −188 at 7708. Their reduced ratios are 16260407/17676568 and 2152265/2293023. In particular the 7708 repeat uses a square divisor 235², rather than a large reduced denominator obtained from a nearly balanced coprime split.
* At T=1373 the **full** minimum-phase minus board with both singleton endpoints pinned fits at side **17917453517**, exactly 2124v−895. Its extra 7708 query can use offset **+25** and the reduced ratio **738259/796412**; its common factor is 22257. Use offset −165 for the extra 7316 query. The centered 7708 product, not either emergency query, sets the side on the displayed board. The endpoint formulas are unchanged, and all 190 distances are at least three.

The allowed masks are from the [minimum-cap singleton census](https://github.com/eliottcassidy2000/math/blob/890d99c49b2c187a66091184d3e4d24d59639732/research/collatz-price-three-singleton-6016-endpoints-at-7708.md). The following checks exact products and the actual quotient words, not just a numerical ratio target. The seed and crop are witnesses, not global optima or asymptotic claims.

```js
const a=[164n,184n,84n,124n,94n,144n,104n,129n,59n,64n];
const g=(a,b)=>b?g(b,a%b):a;
const mod=(a,b)=>(a%b+b)%b;
const N=v=>v*(2124n*v-895n);
const v0=6144n*42n+1n;
for(const [l,c,x,z,d,p,q] of [
 [1829n,-1n,487812210n,530297040n,30n,16260407n,17676568n],
 [1927n,-188n,505782275n,538860405n,235n,2152265n,2293023n]
])if(x*z!==l*N(v0)+c||g(x,z)!==d||x!==d*p||z!==d*q)throw Error('small seed');
const v=6144n*1373n+1n,U=2124n*v-895n;
const rows=[
 [3612n,0n,11211062577n,12174161419n],
 [4032n,0n,12230250084n,12457281452n],
 [5704n,0n,13792614953n,15626833882n],
 [6016n,-376n,14608841176n,15560736583n],
 [6136n,0n,14837216927n,15626833882n],
 [6192n,-387n,15036227487n,15560736583n],
 [7176n,0n,16337144513n,16597564698n],
 [7224n,0n,16018491489n,17040966134n],
 [7316n,0n,16299624757n,16960325437n],
 [7316n,-165n,15765420286n,17535018754n],
 [7488n,0n,16597564698n,17047455144n],
 [7544n,0n,16337144513n,17448721862n],
 [7708n,0n,16255618951n,U],
 [7708n,25n,16431430563n,17725741884n]
];
const M=a.map(x=>(x*N(v)-mod(x*1229n-4n*1227n,6144n))/4n);
M.push(...M.map(x=>x+12n));
const P=rows.map(([y,c,x,z])=>{
 if(x*z!==y/4n*N(v)+c||x<1n||x>z||z>U)throw Error('physical board');
 return x*z;
});
if(new Set(P).size!==14||rows.at(-1)[2]!==22257n*738259n||rows.at(-1)[3]!==22257n*796412n||g(738259n,796412n)!==1n)throw Error('ratio');
let D=14;
for(let i=0;i<20;i++)for(let j=0;j<i;j++)D=Math.min(D,P.reduce((d,p)=>d+Number((p/M[i]^p/M[j])&1n),0));
if(D!==3)throw Error('distance');
```
