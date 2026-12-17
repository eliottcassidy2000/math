# Eta-square order through two more Gilbreath layers: exact 64-bit exceptions

Write Q(p)=(p²−1)/24 and D for one absolute adjacent difference. Consider comparisons between consecutive entries of D^j p and the corresponding entries of D^j Q(p), on windows of actual consecutive primes greater than 3 and below 2^64. Only comparisons that are strict before transformation are counted as potential failures.

| Compared row j | Behavior of strict comparisons |
|---|---|
| 1 | All preserved, by the [adjacent-gap result](https://github.com/eliottcassidy2000/math/blob/65b19fe9f76dd06fcfaf9edb0ebf624edbe4a183/research/eta-prime-square-preserved-gap-order-through-64-bit.md) |
| 2 | All preserved |
| 3 | Exactly one tie and one reversal |

The tie is on (17,19,23,29,31), where the ordinary third-row pair is (0,2) and the eta third-row pair is (2,2). The reversal is on (19,23,29,31,37): (2,0) becomes (2,4). Thus iterating the strict comparison transport is valid for one more layer but already fails at the third. Ties themselves follow a separate rule.

## Row two: exact signed tie law

For four successive primes p<q<r<s, write a=q−p, b=r−q, c=s−r. Let B₁=|b−a|, B₂=|c−b|. Put u=sgn(b−a) and v=sgn(c−b), giving the value +1 to zero. The source's first-row theorem proves these are the signs of the corresponding signed second eta differences. After multiplying the eta second-row entries by 24, their difference (second minus first) is exactly
```
2q(B₂−B₁) + 2b B₂ + v(b²+c²) − u(a²+b²).
```
The remainder has absolute value at most 6G² if the three gaps are ≤G. The nonzero B₂−B₁ has magnitude at least 2 because all gaps are even. Hence every strict comparison survives for q>3G²/2.

If B₁=B₂>0 and the gaps form a monotone arithmetic progression, the displayed difference is 6b|b−a|>0. For a reflection c=a with a≠b it is −2a(a+b)sgn(b−a): an actual peak of gaps makes the transformed second row decrease; a valley makes it increase. If a=b=c the second-row tie survives. The tie effects hold on the full covered prime range, not just asymptotically. For example (5,7,11,13) gives equal ordinary values, but eta values 2 then 1; (7,11,13,17) reverses the tilt, giving 1 then 3.

## Row three: finite census covers every possible failure

On four successive gaps ≤G the five-site span satisfies R≤4G. Fix starting prime P and common scale H=2P+R. The [two-largest-Pascal-weights decoder bound](https://github.com/eliottcassidy2000/math/blob/71bea0b8785305b07ba84812db43db627c803293/research/gilbreath-eta-square-pascal-disjoint-mass-decoder.md) gives |24D³Q−H D³p|≤3R²/4 on either four-input subwindow, using the same containing interval. Their comparison error is therefore at most 3R²/2. A strict original comparison has magnitude at least 2, so it survives for P>6G². An exact sieve below that cutoff found just the two displayed exceptions.

The external numerical input is the [fully analyzed prime-gap range](https://primegap-list-project.github.io/fully-analyzed/) below 2^64, where G=1550 (also [Visser's maximal-gap table](https://warwick.ac.uk/fac/sci/maths/people/staff/visser/large_gaps_between_primes.pdf#page=22)). The last row-two comparison needing a direct check has middle prime at most 3,603,750; the last row-three comparison needing one starts at most 14,415,000. The sieve includes a further 10,000 integers to complete both kinds of window. No Cramér-scale conjecture or testing of all 64-bit primes is used here; the published range-wide gap bound is the external computational premise.

## Exact integer replay for the small range

```js
const G=1550,T=6*G*G,N=T+10000,P=[],m=new Uint8Array(N+1);
for(let p=2;p<=N;p++)if(!m[p]){
  if(p>3)P.push(p);
  if(p*p<=N)for(let n=p*p;n<=N;n+=p)m[n]=1;
}
function fold(x){return x.slice(1).map((u,i)=>Math.abs(u-x[i]))}
function pair(x,j){while(j--)x=fold(x);return x}
let cases2=0,cases3=0,strict3=0;const ex=[];
for(let i=0;i+4<P.length&&P[i]<=T;i++){
  if(P[i+1]<=3*G*G/2){
    cases2++;
    const p=P.slice(i,i+4),[a,b]=pair(p,2),[A,B]=pair(p.map(x=>x*x-1),2);
    if(a!==b&&Math.sign(b-a)!==Math.sign(B-A))throw Error("row two");
  }
  cases3++;
  const p=P.slice(i,i+5),[a,b]=pair(p,3),[A,B]=pair(p.map(x=>x*x-1),3);
  if(a!==b){strict3++;if(Math.sign(b-a)!==Math.sign(B-A))ex.push([p,a,b,A/24,B/24]);}
}
if(cases2!==256973||cases3!==935319||strict3!==840429||
 JSON.stringify(ex)!==JSON.stringify([[[17,19,23,29,31],0,2,2,2],[[19,23,29,31,37],2,0,2,4]]))throw Error("census");
```

These are **local** order comparisons on primes above 3. They do not transform or prove the prime-2 leading wall. The failure at depth three gives concrete hostile controls for any proposed comparison-only invariant beyond the [marked curvature decoder](https://github.com/eliottcassidy2000/math/blob/35763f5a979353a265966409508c7f2cf2f7b942/research/gilbreath-eta-central-prime-binomial-window.md).
