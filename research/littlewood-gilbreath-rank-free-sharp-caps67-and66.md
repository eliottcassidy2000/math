# Rank-free sharp caps 67, 66 and 62 at depths ten, eleven and sixteen

Extend the [depth-five rank-free certificate](https://github.com/eliottcassidy2000/math/blob/88d9a1cf81bc76e729e9cf7a0d8e62f312ec481a/research/cauchy-gilbreath-rank-free-sharp-cap71-depth-five.md) by placing a near-top ancestor **before** its word grows. On the same 3-to-16,290,089 prime prefix, all first sixteen row caps can be proved with one ordinary prime-witness chain, a small arithmetic wheel, and a finite bank of other prime or composite witnesses. No indexed prime ranks, measured gaps, indexed parity tape or supplied reset are needed for the upper bound.

| Last depth | Sharp cap | Outside raw half-gap cap B | Marked transitions | Prime-chain jumps | Additional proper-divisor checks | Additional prime witnesses |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 6 (and hence through 9 as an upper bound) | 70 | 71 | 9 | 125,708 | 10 | 2 |
| 10 | 67 | 68 | 21 | 132,273 | 31 | 6 |
| 11 | 66 | 67 | 25 | 133,785 | 41 | 8 |
| 16 | 62 | 63 | 46 | 142,403 | 98 | 30 |

The cap profile is 77,74,73,72,72,71,70,70,70,70,67,66,65,64,64,63,62. One local actual consecutive-prime word, beginning 4,652,353, witnesses every exact lower bound in that profile. Checking its local adjacency is used for sharpness only. The separate [depth-six certificate](https://github.com/eliottcassidy2000/math/blob/44af80fe8fb5fe6ff8492ae6dac79a467ee24f75/research/cauchy-gilbreath-rank-free-sharp-cap70-depth-six.md) uses fewer chain jumps and more local checks; the budgets above need not minimize either resource.

## Proof: place first, then grow only a hot ancestor

Let a proposed bad output at depth t be at least T. In a nonnegative absolute-difference row, at least one parent of a value >=T is also >=T. Follow such a parent until row one. A row-one difference >=T from two positive raw half-gaps requires one of those two gaps >=T+1. A chain with every ordinary jump <=2B then pins that raw gap to a marked exceptional transition whenever T>=B. Every target in the table satisfies this condition. Marked transitions have length at most 154, which also proves the top cap 77.

Seed the search with every possible raw gap >=B+1 placed in one of the marked transitions. The raw gap's endpoints need only fit inside the marked transition; the verifier does not assume that either the raw candidate or the whole marked transition is a genuine gap. Grow each surviving placed word by one new endpoint on either side, keeping only words whose apex is >=T, whose proper internal rows obey any previously certified caps, and whose named sites pass the explicit wheel and show no arithmetic contradiction. A true bad cone would have its whole hot ancestry in this search. Deduplicate equal positioned words, not arbitrary overlapping parent histories.

For the arithmetic tests, every prime above a wheel prime avoids that residue zero; the verifier separately allows the wheel prime itself. The wheel uses primes through 31. A certified prime strictly inside a proposed gap, or a proper divisor of a proposed endpoint, kills the candidate. Use the same fixed bank of such observations at every depth. After finitely many growth stages no candidate reaches the forbidden apex for any row up to the stated depth. A sparse chain establishes only the cap and skipped-prime obstructions; its witnesses are not assumed consecutive.

For comparison, [the 315-gap patch](https://github.com/eliottcassidy2000/math/blob/95e5ebae45d63551c7228cf1a89ea1e310e9f69e/research/littlewood-gilbreath-promote-exception-patches-by-exact-wheel.md) uses fewer chain jumps for cap 67 but needs exact patch gaps. The two are different observation budgets. Sparse local arithmetic is not a proof of a binary reset or of the infinite wall.

## Complete replay

A divisor equal to 0 means a primality witness instead. For this replay the full sieve finds a witness chain and checks primality; the logical verifier only needs the generated chain, the pinned tests, and their stated arithmetic properties. All gap/rank arrays may be omitted from the verifier.

```js
const DATA=[{"B":71,"D":6,"marks":[[2010733,2010881],[4652353,4652507],[6034247,6034393],[7230331,7230479],[8421251,8421403],[11113933,11114087],[11981443,11981587],[13626257,13626407],[15203977,15204131]],"chain":125708,"tests":[[4652519,349],[11114099,191],[8421247,59],[11114111,1559],[13626253,73],[4652561,881],[11114137,47],[4652567,0],[4652537,701],[4652579,0],[7230259,967],[13626233,1543]]},{"B":68,"D":10,"marks":[[2010733,2010881],[3826019,3826157],[4652353,4652507],[6034247,6034393],[7230331,7230479],[7621259,7621399],[7743233,7743371],[8421251,8421403],[8917523,8917663],[10156049,10156187],[10270451,10270591],[10343761,10343903],[11113933,11114087],[11501881,11502019],[11981443,11981587],[13626257,13626407],[14001769,14001907],[14087179,14087317],[14246971,14247113],[14518211,14518351],[15203977,15204131]],"chain":132273,"tests":[[4652519,349],[11114099,191],[8421247,59],[11114111,1559],[13626253,73],[4652561,881],[11114137,47],[4652567,0],[4652537,701],[4652579,0],[7230259,967],[13626233,1543],[2010719,131],[15204139,103],[8421509,0],[13626241,61],[7230313,53],[4652581,0],[13626409,2003],[2010907,97],[6034421,41],[8421221,107],[15204143,1951],[8421401,401],[11114189,0],[6034423,163],[4652617,0],[4652591,1217],[4652327,59],[8421451,1259],[2010707,47],[11114167,43],[4652597,1667],[4652539,983],[4652563,59],[4652621,557],[11114177,73]]},{"B":67,"D":11,"marks":[[2010733,2010881],[3826019,3826157],[4652353,4652507],[6034247,6034393],[6371401,6371537],[7230331,7230479],[7621259,7621399],[7743233,7743371],[8421251,8421403],[8917523,8917663],[9286663,9286799],[10156049,10156187],[10270451,10270591],[10343761,10343903],[11113933,11114087],[11501881,11502019],[11521051,11521187],[11981443,11981587],[12475513,12475649],[13626257,13626407],[14001769,14001907],[14087179,14087317],[14246971,14247113],[14518211,14518351],[15203977,15204131]],"chain":133785,"tests":[[4652519,349],[11114099,191],[8421247,59],[11114111,1559],[13626253,73],[4652561,881],[11114137,47],[4652567,0],[4652537,701],[4652579,0],[7230259,967],[13626233,1543],[15204139,103],[8421509,0],[13626241,61],[2010719,131],[7230313,53],[4652581,0],[2010907,97],[8421221,107],[13626409,2003],[15204143,1951],[8421401,401],[11114189,0],[6034421,41],[4652617,0],[4652591,1217],[4652327,59],[8421451,1259],[11114167,43],[6034423,163],[4652597,1667],[2010623,1259],[4652539,983],[4652563,59],[4652621,557],[11114177,73],[8421437,733],[11114119,389],[2010917,941],[8421449,109],[8421139,457],[15203861,0],[11113913,0],[13626427,881],[7230143,71],[2010643,1409],[4652651,193],[11114153,53]]},{"B":63,"D":16,"marks":[[1357201,1357333],[1561919,1562051],[2010733,2010881],[3826019,3826157],[3851459,3851587],[3933599,3933731],[4652353,4652507],[5518687,5518817],[5888741,5888873],[6034247,6034393],[6371401,6371537],[6958667,6958801],[7230331,7230479],[7621259,7621399],[7743233,7743371],[8001359,8001491],[8421251,8421403],[8917523,8917663],[9286663,9286799],[9810653,9810781],[10156049,10156187],[10270451,10270591],[10343761,10343903],[11067317,11067449],[11113933,11114087],[11188759,11188889],[11296673,11296801],[11501881,11502019],[11521051,11521187],[11981443,11981587],[12475513,12475649],[12703367,12703501],[12809359,12809491],[12819197,12819329],[13346903,13347031],[13626257,13626407],[13738717,13738849],[14001769,14001907],[14087179,14087317],[14246971,14247113],[14518211,14518351],[14925917,14926049],[15203977,15204131],[15438323,15438457],[15641777,15641911],[15856067,15856201]],"chain":142403,"tests":[[4652519,349],[11114099,191],[8421247,59],[11114111,1559],[13626253,73],[4652561,881],[11114137,47],[4652567,0],[4652537,701],[4652579,0],[7230259,967],[13626233,1543],[7230313,53],[8421509,0],[13626241,61],[15204139,103],[2010731,317],[4652581,0],[8421221,107],[2010907,97],[4652327,59],[15204143,1951],[8421401,401],[11114189,0],[13626427,881],[6034421,41],[4652617,0],[4652591,1217],[8421451,1259],[11114167,43],[6034423,163],[4652597,1667],[4652539,983],[4652563,59],[4652621,557],[11114177,73],[8421173,0],[8421437,733],[11114119,389],[13626409,2003],[2010719,131],[7230329,223],[2010917,941],[8421449,109],[11114153,53],[4652651,193],[6034417,487],[11113913,0],[15203983,43],[2010971,0],[7230493,43],[11114161,67],[4652341,601],[8421169,193],[11114263,0],[4652699,0],[2010919,859],[4652569,191],[11113867,233],[4652629,1979],[4652653,61],[4652689,0],[11113939,101],[15203957,0],[8421421,43],[14247137,1811],[11114287,0],[2010937,1009],[8421227,0],[11981591,199],[2010707,47],[11114197,107],[11114237,479],[13626187,157],[11114249,461],[11114261,61],[11114291,193],[6371543,2003],[11114269,71],[8421191,0],[13626247,53],[2010929,0],[7743227,2333],[2010653,0],[11114347,0],[12475651,1783],[10343917,1777],[11113889,59],[10156193,541],[8421211,1129],[11114149,197],[7230497,103],[6034403,0],[11114281,83],[13626421,739],[11114273,79],[11114353,0],[4652723,0],[15203807,0],[11114293,601],[4652719,0],[4652717,457],[2010727,0],[11113877,821],[15204151,37],[14087159,347],[15203953,0],[2010977,0],[7230337,211],[14001913,107],[8421433,617],[10270357,0],[11113871,1669],[2010661,53],[10156019,37],[11114339,43],[11114351,167],[4652657,137],[11114239,41],[8421019,227],[13626191,3511],[4652677,0],[10270619,461],[4652707,811],[10343533,53],[4652633,2153],[4652639,37],[4652737,0]]}];
const SHARP=[4652353,4652507,4652513,4652521,4652533,4652551,4652567,4652579,4652581,4652603,4652617,4652623,4652677,4652689,4652699,4652719,4652723,4652737];

const N=16290089,bad=new Uint8Array(N+1),p=[];
for(let d=3;d*d<=N;d+=2)if(!bad[d])for(let x=d*d;x<=N;x+=d+d)bad[x]=1;
for(let d=3;d<=N;d+=2)if(!bad[d])p.push(d);
const prime=x=>x>=3&&x<=N&&(x&1)&&!bad[x];
const C=[77,74,73,72,72,71,70,70,70,70,67,66,65,64,64,63,62];
const Q=[3,5,7,11,13,17,19,23,29,31];
const unit=x=>Q.every(q=>x===q||x%q!==0);
function fold(v,t){
 const a=Int16Array.from({length:v.length-1},(_,i)=>(v[i+1]-v[i])/2);
 if(a.some(x=>x<1||x>77))return -1;
 for(let r=1;r<a.length;r++)for(let i=0;i<a.length-r;i++){
  a[i]=Math.abs(a[i]-a[i+1]);if(r<t&&a[i]>C[r])return -1;
 }
 return a[0];
}
function verify(F){
 const {B,D,marks,tests}=F,short=2*B,chain=[3],composite=new Set(),extraPrime=new Set();
 for(const [x,d] of tests){
  if(d){if(d<=1||d>=x||x%d)throw Error("factor");composite.add(x);}
  else{if(!prime(x))throw Error("extra prime");extraPrime.add(x);}
 }
 // Generate a suitable chain. The verifier uses only the primality and
 // jump lengths of the emitted chain, not how it was selected.
 let j=0;
 for(const [a,b] of [...marks,[N,N]]){
  if(a<p[j]||!prime(a)||!prime(b)||b<a||b-a>154)throw Error("mark");
  while(p[j]<a){let k=j+1;while(p[k]<=a&&p[k]-p[j]<=short)k++;
   if(--k===j||!prime(p[k])||p[k]-p[j]>short)throw Error("chain");
   chain.push(p[k]);j=k;
  }
  if(a!==b){while(p[j]<b)j++;if(p[j]!==b)throw Error("anchor");chain.push(b);}
 }
 if(chain.length-1!==F.chain)throw Error("chain length");
 const known=[...new Set([...chain,...extraPrime])].sort((a,b)=>a-b);
 const floor=new Int32Array(N+1);
 for(let x=0,i=0;x<=N;x++){if(known[i]===x)i++;floor[x]=i;}
 const past=(a,b)=>floor[b-1]!==floor[a];
 for(let t=1;t<=D;t++){
  const want=C[t]+1;if(want<B)throw Error("no large raw anchor");
  let S=new Map();
  const add=(A,x)=>{if(!x.some(z=>composite.has(z))&&fold(x,t)>=want)A.set(x.join(),x);};
  for(const [a,b] of marks)for(let u=a;u+2*(B+1)<=b;u+=2)if(unit(u))
   for(let v=u+2*(B+1);v<=b;v+=2)if(unit(v)&&!past(u,v))add(S,[u,v]);
  for(let len=1;len<=t;len++){
   const A=new Map();
   for(const x of S.values()){
    const l=x[0],r=x.at(-1);
    for(let y=l-2;y>=Math.max(3,l-154);y-=2){if(past(y,l))break;if(unit(y))add(A,[y,...x]);}
    for(let y=r+2;y<=Math.min(N,r+154);y+=2){if(past(r,y))break;if(unit(y))add(A,[...x,y]);}
   }
   S=A;
  }
  if(S.size)throw Error("survivor "+t+" "+S.values().next().value);
 }
}
for(const f of DATA)verify(f);
for(let i=0;i<SHARP.length;i++){
 if(!prime(SHARP[i]))throw Error("sharp prime");
 if(i)for(let z=SHARP[i-1]+2;z<SHARP[i];z+=2)if(prime(z))throw Error("sharp adjacency");
}
for(let d=0;d<C.length;d++)if(fold(SHARP.slice(0,d+2),0)!==C[d])throw Error("not sharp "+d);
```
