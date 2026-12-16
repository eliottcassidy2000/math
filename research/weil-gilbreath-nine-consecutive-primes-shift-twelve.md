# An eight-gap cap-18 packet on nine actual consecutive primes

At half-gap shift **12**, the start
```
374384813212183110411575359295630101361749
```
has its next eight consecutive primes at relative offsets
```
0, 24, 52, 90, 130, 154, 214, 238, 262.
```
Their gaps are (24,28,38,40,24,60,24,24). This is the first locally admissible shift for eight gaps. It meets the [sharp integer divisor cap 89](https://github.com/eliottcassidy2000/math/blob/b1b41eadf66b8d5e3395a08c57ab7e1378c5f23e/research/gilbreath-eight-gap-sharp-integer-89-fractional-79.md), using the first of the [two sharp classes](https://github.com/eliottcassidy2000/math/blob/a4789e540c0e6e55cc1a1547ca75b257c52ac627/research/gilbreath-shift-twelve-eight-gap-exact-two-sharp-crt-classes.md) at progression index **15,751,141** (indices begin at zero). No claim is made that this is the least start outside this progression. This extends the [actual small-start six-gap witnesses](https://github.com/eliottcassidy2000/math/blob/89e064f47c6d92a48cca487fc5e76669d4df54e2/research/weil-gilbreath-six-gap-consecutive-prime-witnesses.md); it does not say that the entire synthetic tail occurs, or that its left wall begins at 2.

The discovery search used a segmented congruence sieve in the progression index and a base-2 strong probable-prime screen. The proof below uses neither a conditional prime-tuples theorem nor probable primality. At every large certificate node, the certified factor F divides n−1 and exceeds the square root of n; for each prime q dividing F the recorded witness a satisfies the two conditions of Pocklington's criterion. Small nodes are checked by trial division. Every intervening integer has a checked proper divisor at most 89. Odd interior offsets have divisor 2; the two residual even offsets 132 and 204 have 83 and 89, respectively.

```js
const n=374384813212183110411575359295630101361749n,
 M=23768741896345550770650537601358310n,
 r=8210236955500400079810833569030039n;
const E=[0,24,52,90,130,154,214,238,262];
const DB=new Map([["211823766157880813",[["2",2,"2"],["13",1,"2"],["10711",1,"2"],["456899",1,"2"]]],["5163833301115763031064356652622651",[["2",1,"2"],["5",2,"3"],["3779",1,"2"],["211823766157880813",1,"2"]]],["31198734434348592534297946607969175113479",[["2",1,"3"],["3",1,"2"],["23",1,"2"],["43781",1,"2"],["5163833301115763031064356652622651",1,"2"]]],["374384813212183110411575359295630101361749",[["2",2,"2"],["3",1,"3"],["31198734434348592534297946607969175113479",1,"2"]]],["13383210000673",[["2",5,"5"],["3",2,"2"],["59",1,"2"],["83",1,"2"],["1327",1,"2"]]],["1051863193397741144582231581",[["2",2,"2"],["3",1,"3"],["5",1,"2"],["7",1,"2"],["89",1,"2"],["229",1,"2"],["13383210000673",1,"2"]]],["374384813212183110411575359295630101361773",[["2",2,"2"],["3",2,"2"],["11",1,"3"],["41",1,"2"],["78887",1,"2"],["277891",1,"2"],["1051863193397741144582231581",1,"2"]]],["413568919",[["2",1,"3"],["3",2,"2"],["7",2,"2"],["468899",1,"2"]]],["812351525808887599",[["2",1,"3"],["3",1,"3"],["229",1,"2"],["413568919",1,"2"]]],["63363419013093232723",[["2",1,"2"],["3",1,"3"],["13",1,"2"],["812351525808887599",1,"2"]]],["374384813212183110411575359295630101361801",[["2",3,"3"],["5",2,"2"],["19",1,"2"],["63363419013093232723",1,"2"]]],["32366071",[["2",1,"3"],["3",2,"3"],["5",1,"5"],["11",1,"2"],["32693",1,"2"]]],["17857656013541",[["2",2,"2"],["5",1,"2"],["7",2,"2"],["563",1,"2"],["32366071",1,"2"]]],["374384813212183110411575359295630101361839",[["2",1,"3"],["3",1,"3"],["7",1,"3"],["11",1,"2"],["19",1,"2"],["29",1,"2"],["61",1,"2"],["71",1,"2"],["12911",1,"2"],["17857656013541",1,"2"]]],["895645033",[["2",3,"5"],["3",1,"2"],["83",1,"2"],["449621",1,"2"]]],["483648317821",[["2",2,"2"],["3",3,"2"],["5",1,"2"],["895645033",1,"2"]]],["5735766225645024532954123481",[["2",3,"3"],["5",1,"3"],["577",1,"2"],["483648317821",1,"2"]]],["374384813212183110411575359295630101361879",[["2",1,"29"],["5735766225645024532954123481",1,"2"]]],["10419066931125971",[["2",1,"2"],["5",1,"2"],["13",4,"2"],["109",1,"2"],["3023",1,"2"]]],["679442107977499043284937",[["2",3,"3"],["10419066931125971",1,"2"]]],["374384813212183110411575359295630101361903",[["2",1,"5"],["679442107977499043284937",1,"2"]]],["8103947",[["2",1,"2"],["1999",1,"2"]]],["1694972930839",[["2",1,"3"],["3",1,"5"],["11",1,"2"],["3169",1,"2"],["8103947",1,"2"]]],["424834795277210317",[["2",2,"2"],["3",1,"2"],["20887",1,"2"],["1694972930839",1,"2"]]],["18936723389723925571108073537",[["2",6,"3"],["487",1,"2"],["424834795277210317",1,"2"]]],["374384813212183110411575359295630101361963",[["2",1,"2"],["1999",1,"2"],["18936723389723925571108073537",1,"2"]]],["33037889239",[["2",1,"3"],["3",2,"13"],["10061",1,"2"],["182431",1,"2"]]],["9250608986921",[["2",3,"3"],["5",1,"2"],["7",1,"2"],["33037889239",1,"2"]]],["279235175568137271592357",[["2",2,"2"],["3",1,"5"],["13",1,"2"],["9250608986921",1,"2"]]],["374384813212183110411575359295630101361987",[["2",1,"2"],["13",2,"2"],["331",1,"2"],["4357",1,"2"],["279235175568137271592357",1,"2"]]],["1494773220336923",[["2",1,"2"],["53857",1,"2"],["60103",1,"2"]]],["374384813212183110411575359295630101362011",[["2",1,"2"],["5",1,"3"],["59",1,"2"],["179",1,"2"],["1021",1,"2"],["109883",1,"2"],["1494773220336923",1,"2"]]]]);
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a<0n?-a:a;};
function pow(a,e,n){let r=1n;while(e){if(e&1n)r=r*a%n;a=a*a%n;e>>=1n;}return r;}
const done=new Set();
function prime(n){
 if(done.has(n))return;
 if(n<=500000n){
  if(n<2n)throw Error('small');
  for(let k=2n;k*k<=n;k++)if(n%k===0n)throw Error('small composite');
 }else{
  const C=DB.get(String(n));if(!C)throw Error('missing certificate');
  let F=1n;const qs=new Set();
  for(const [s,e,a0] of C){
   const q=BigInt(s),a=BigInt(a0);prime(q);
   if(qs.has(s)||!Number.isInteger(e)||e<1)throw Error('valuation');
   qs.add(s);F*=q**BigInt(e);
   if(pow(a,n-1n,n)!==1n||gcd(pow(a,(n-1n)/q,n)-1n,n)!==1n)throw Error('Pocklington');
  }
  if((n-1n)%F||F*F<=n)throw Error('insufficient factorization');
 }
 done.add(n);
}
if(n!==r+15751141n*M)throw Error('start class');
const P=[2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n,41n,43n,47n,53n,59n,61n,67n,71n,73n,79n,83n,89n];
for(const p of P)prime(p);
let last=0;
for(let i=0;i<=262;i++){
 const x=n+BigInt(i);
 if(E.includes(i)){prime(x);continue;}
 let p=P.find(p=>x%p===0n&&x>p);
 if(!p)throw Error('uncovered interior '+i);
 last=Math.max(last,Number(p));
}
if(last!==89)throw Error('actual cap');

```
