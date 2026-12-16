# Factorability adds nine units to the binding additive radius

**Finite exact.** The [two-modulus additive carry proof](https://github.com/eliottcassidy2000/math/blob/f8e3efea81b1aeba36e76a137a2c943fee811a4b/research/collatz-binding-word-additive-carry-obstruction.md) forces the smaller summand in any carry-free split of the binding product R=287593994427270674814 into 1 through 693. Both summands must factor into a pair of integers in [1,U], with U=17917453517. The largest admissible smaller summand is exactly **684**:
```
P = 1 × 684,
Q = 16533308046 × 17394824655,
P + Q = R.
```
The nine values 685 through 693 fail by complete certified factorization of R−P: no divisor lies in [ceil((R−P)/U),U]. The witness yields exact factorable grid radius **N−684 = 151146495560251937**, nine above the relaxed radius. As in the relaxed argument the smaller summand is the bottleneck: its nearest positive grid point is N, and at P=684 the other summand lies much closer to 1903N than N−684.

**No shared row at any radius.** A shared row label is a positive common factor u in the table factorizations of the two summands. Since P<=693, such a label must be at most 693. But Q>=R−693>693U, so no physical factorization of Q uses such a label in either slot. This rules out a carry-free additive realization by reading two entries in the same row or column, even if the grid restriction is discarded. Distinct physical rows do realize the enlarged-radius witness above.

The replay uses elementary division for primes below 10000 and recursive Lucas certificates otherwise; it makes no probable-prime assumption. The prior interval proof verifies the twenty-bit XOR identity throughout [1,693]. This is a pinned product/factorization result, not a Collatz descent estimate.

```js
const [D,C]=[{"685":[["7",1],["53",1],["271",1],["397",1],["344371",1],["20922787",1]],"686":[["2",4],["1409",1],["29082551",1],["438648187",1]],"687":[["3",1],["89797",1],["1067570907815297",1]],"688":[["2",1],["337",1],["13807",1],["15797",1],["1956347381",1]],"689":[["5",3],["613",1],["1153",1],["2657",1],["1225147741",1]],"690":[["2",2],["3",1],["43",1],["5113",1],["8467",1],["12874333609",1]],"691":[["17",1],["19",1],["29",1],["929791",1],["33021283859",1]],"692":[["2",1],["7",1],["37",1],["241",1],["15287",1],["150699129937",1]],"693":[["3",2],["11",1],["59",1],["49237115977961081",1]]},{"10331":[2,[["2",1],["5",1],["1033",1]]],"11941":[10,[["2",2],["3",1],["5",1],["199",1]]],"13807":[5,[["2",1],["3",2],["13",1],["59",1]]],"15287":[5,[["2",1],["7643",1]]],"15797":[2,[["2",2],["11",1],["359",1]]],"16141":[6,[["2",2],["3",1],["5",1],["269",1]]],"18671":[7,[["2",1],["5",1],["1867",1]]],"20773":[2,[["2",2],["3",2],["577",1]]],"43051":[2,[["2",1],["3",1],["5",2],["7",1],["41",1]]],"83093":[2,[["2",2],["20773",1]]],"89681":[3,[["2",4],["5",1],["19",1],["59",1]]],"89797":[5,[["2",2],["3",1],["7",1],["1069",1]]],"110321":[6,[["2",4],["5",1],["7",1],["197",1]]],"128971":[2,[["2",1],["3",2],["5",1],["1433",1]]],"344371":[2,[["2",1],["3",1],["5",1],["13",1],["883",1]]],"717449":[3,[["2",3],["89681",1]]],"929791":[3,[["2",1],["3",2],["5",1],["10331",1]]],"936179":[2,[["2",1],["29",1],["16141",1]]],"1074691":[15,[["2",1],["3",2],["5",1],["11941",1]]],"1150867":[2,[["2",1],["3",2],["17",1],["3761",1]]],"1289711":[11,[["2",1],["5",1],["128971",1]]],"15444941":[2,[["2",2],["5",1],["7",1],["110321",1]]],"20922787":[3,[["2",1],["3",5],["43051",1]]],"29082551":[7,[["2",1],["5",2],["7",1],["83093",1]]],"101276297":[3,[["2",3],["11",1],["1150867",1]]],"438648187":[2,[["2",1],["3",1],["9293",1],["7867",1]]],"1225147741":[2,[["2",2],["3",1],["5",1],["19",1],["1074691",1]]],"1956347381":[3,[["2",2],["5",1],["13",2],["31",1],["18671",1]]],"7715446547":[2,[["2",1],["19",1],["283",1],["717449",1]]],"1067570907815297":[3,[["2",7],["23",1],["47",1],["7715446547",1]]],"12874333609":[17,[["2",3],["3",2],["191",1],["936179",1]]],"33021283859":[2,[["2",1],["1069",1],["15444941",1]]],"150699129937":[10,[["2",4],["3",1],["31",1],["101276297",1]]],"1552241991739":[3,[["2",1],["3",1],["29",1],["6917",1],["1289711",1]]],"49237115977961081":[3,[["2",3],["5",1],["13",1],["61",1],["1552241991739",1]]]}];
const R=287593994427270674814n,U=17917453517n,N=151146495560252621n;
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a<0n?-a:a;};
const pow=(a,n,m)=>{let x=1n;for(;n;n>>=1n){if(n&1n)x=x*a%m;a=a*a%m;}return x;};
const done=new Set();
function checkPrime(p) {
 if(done.has(p))return;
 if(p<10000n) {
  if(p<2n)throw Error("not prime");
  for(let i=2n;i*i<=p;i++)if(p%i===0n)throw Error("small composite");
 }else{
  const [b,F]=C[String(p)];let product=1n; const a=BigInt(b);
  for(const [s,e] of F) {
   const q=BigInt(s);checkPrime(q);product*=q**BigInt(e);
   if(gcd(pow(a,(p-1n)/q,p)-1n,p)!==1n)throw Error("Lucas divisor");
  }
  if(product!==p-1n||pow(a,p-1n,p)!==1n)throw Error("Lucas product");
 }
 done.add(p);
}
for(let p=685n;p<=693n;p++){
 const n=R-p;let divisors=[1n],product=1n;
 for(const [s,e] of D[String(p)]){
  const q=BigInt(s);checkPrime(q);product*=q**BigInt(e);
  const next=[];
  for(let j=0;j<=e;j++)for(const d of divisors)next.push(d*q**BigInt(j));
  divisors=next;
 }
 if(product!==n||divisors.some(d=>d<=U&&n/d<=U))throw Error("factor sieve");
}
const z=R-684n;
if(16533308046n*17394824655n!==z||17394824655n>U)throw Error("witness");
const delta=1903n*N-z;
if(delta<0n||delta>N-684n||z<=693n*U)throw Error("radius or row");
```
