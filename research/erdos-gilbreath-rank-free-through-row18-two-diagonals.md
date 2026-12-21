# Rank-free sharp cap 61 at rows 17 and 18

On the same million-half-gap panel, Littlewood's [rank-free certificate through row 16](https://github.com/eliottcassidy2000/math/blob/b0e4a1e84a2f67a05249fbff835410b0f82da76e/research/littlewood-gilbreath-rank-free-sharp-caps67-and66.md) extends to **sharp cap 61 at rows 17 and 18**. A single chain of **146,302 prime-to-prime jumps**, a small wheel through 31, **120 proper-divisor checks** and **52 extra primes** verify the cap profile
```
77,74,73,72,72,71,70,70,70,70,67,66,65,64,64,63,62,61,61.
```
There are 65 marked transitions; ordinary jumps are at most 124. No ranked gaps, indexed parity or measured heights are used in the cap verification. This is neither a binary reset nor an infinite-wall result.

## Two boundary diagonals, not a triangle per extension

As in Littlewood's proof, follow any hypothetical output at least T to a raw half-gap at least T+1, using positivity of the raw sequence for the final descent from row one. At every tested depth T≥62, so the large letter lives in a marked chain interval. Grow both ways while checking caps on proper internal rows.

The incremental state stores the left and right boundary diagonals of the current fold triangle. To append one raw half-gap, start the new right boundary at that value. Its next value is the absolute difference between its current value and the old right boundary at the same depth. Repeat until the new apex. The left boundary gains just that apex. Prepending is the reflection. All newly created cells are on the changed diagonal; all old cap checks remain valid. Thus every extension needs a linear pass in the word length instead of a fresh quadratic triangle replay, with exactly the same accepted words and proper-row tests. The largest surviving layer of the finished certificate contains 420 positioned words.

The witness bank was built by studying unresolved placed words under the previous bank, adding proper divisors or interior prime witnesses. For relatively large intermediate layers this can be done early: rejecting a partial word for a genuine arithmetic contradiction also rejects all its descendants. The replay uses only the resulting fixed witness bank, and does not ask whether an unsupported endpoint happens to be prime. The sieve supplies and verifies prime witnesses. Sharpness is a separate local test on the included consecutive prime windows.

## Standalone replay

```js
const F={"B":62,"D":18,"marks":[[1357201,1357333],[1561919,1562051],[1671781,1671907],[1889831,1889957],[2010733,2010881],[3826019,3826157],[3851459,3851587],[3933599,3933731],[4652353,4652507],[4738651,4738777],[5518687,5518817],[5826001,5826127],[5888741,5888873],[6034247,6034393],[6084977,6085103],[6371401,6371537],[6726821,6726947],[6958667,6958801],[7129877,7130003],[7230331,7230479],[7621259,7621399],[7743233,7743371],[8001359,8001491],[8421251,8421403],[8470927,8471053],[8917523,8917663],[9286663,9286799],[9810653,9810781],[10119427,10119553],[10156049,10156187],[10270451,10270591],[10343761,10343903],[11067317,11067449],[11113933,11114087],[11188759,11188889],[11276561,11276687],[11296673,11296801],[11501881,11502019],[11521051,11521187],[11555783,11555909],[11724001,11724127],[11981443,11981587],[12475513,12475649],[12703367,12703501],[12809359,12809491],[12819197,12819329],[13346903,13347031],[13354687,13354813],[13626257,13626407],[13674413,13674539],[13738717,13738849],[14001769,14001907],[14087179,14087317],[14246971,14247113],[14280961,14281087],[14490947,14491073],[14518211,14518351],[14925917,14926049],[15203977,15204131],[15429017,15429143],[15438323,15438457],[15641777,15641911],[15834461,15834587],[15856067,15856201],[16012511,16012637]],"tests":[[4652519,349],[11114099,191],[8421247,59],[11114111,1559],[13626253,73],[4652561,881],[11114137,47],[4652567,0],[4652537,701],[4652579,0],[7230259,967],[13626233,1543],[7230313,53],[8421509,0],[13626241,61],[15204139,103],[2010731,317],[4652581,0],[8421221,107],[2010907,97],[4652327,59],[15204143,1951],[8421401,401],[11114189,0],[13626427,881],[6034421,41],[4652617,0],[4652591,1217],[8421451,1259],[11114167,43],[6034423,163],[4652597,1667],[4652539,983],[4652563,59],[4652621,557],[11114177,73],[8421173,0],[8421437,733],[11114119,389],[13626409,2003],[2010719,131],[7230329,223],[2010917,941],[8421449,109],[11114153,53],[4652651,193],[6034417,487],[11113913,0],[15203983,43],[2010971,0],[7230493,43],[11114161,67],[4652341,601],[8421169,193],[11114263,0],[4652699,0],[2010919,859],[4652569,191],[11113867,233],[4652629,1979],[4652653,61],[4652689,0],[11113939,101],[15203957,0],[8421421,43],[14247137,1811],[11114287,0],[2010937,1009],[8421227,0],[11981591,199],[2010707,47],[11114197,107],[11114237,479],[13626187,157],[11114249,461],[11114261,61],[11114291,193],[6371543,2003],[11114269,71],[8421191,0],[13626247,53],[2010929,0],[7743227,2333],[2010653,0],[11114347,0],[12475651,1783],[10343917,1777],[11113889,59],[10156193,541],[8421211,1129],[11114149,197],[7230497,103],[6034403,0],[11114281,83],[13626421,739],[11114273,79],[11114353,0],[4652723,0],[15203807,0],[11114293,601],[4652719,0],[4652717,457],[2010727,0],[11113877,821],[15204151,37],[14087159,347],[15203953,0],[2010977,0],[7230337,211],[14001913,107],[8421433,617],[10270357,0],[11113871,1669],[2010661,53],[10156019,37],[11114339,43],[11114351,167],[4652657,137],[11114239,41],[8421019,227],[13626191,3511],[4652677,0],[10270619,461],[4652707,811],[10343533,53],[4652633,2153],[4652639,37],[4652737,0],[8421067,0],[8421157,1061],[8421071,0],[11114329,0],[8421163,37],[10270361,0],[3825923,0],[14246759,0],[6034459,0],[14246929,0],[3826159,181],[2010559,0],[10343911,137],[14247127,0],[3825947,0],[14518079,0],[10343681,113],[11501849,0],[7621447,137],[12475663,0],[7230499,353],[2010961,877],[10270399,409],[15203927,593],[11114231,47],[11981341,0],[9286831,0],[11114219,1291],[14518099,0],[8917361,0],[11114179,0],[11114227,499],[15203893,0],[11114317,313],[11114321,41],[4652503,691],[11114309,677],[11114371,0],[4652357,1237],[4652671,47],[11113897,127],[11114333,233],[11114357,97],[4652741,0]],"chain":146302};
const sharp=[[4652353,4652507,4652513,4652521,4652533,4652551,4652567,4652579,4652581,4652603,4652617,4652623,4652677,4652689,4652699,4652719,4652723,4652737,4652741],[4652353,4652507,4652513,4652521,4652533,4652551,4652567,4652579,4652581,4652603,4652617,4652623,4652677,4652689,4652699,4652719,4652723,4652737,4652741,4652743]];
const N=16290089,bad=new Uint8Array(N+1),p=[];
for(let d=3;d*d<=N;d+=2)if(!bad[d])for(let x=d*d;x<=N;x+=d+d)bad[x]=1;
for(let d=3;d<=N;d+=2)if(!bad[d])p.push(d);
const prime=x=>x>=3&&x<=N&&(x&1)&&!bad[x];
const C=[77,74,73,72,72,71,70,70,70,70,67,66,65,64,64,63,62,61,61];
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
 if(chain.length-1!==F.chain)throw Error("chain count");
 const known=[...new Set([...chain,...extraPrime])].sort((a,b)=>a-b);
 const floor=new Int32Array(N+1);
 for(let x=0,i=0;x<=N;x++){if(known[i]===x)i++;floor[x]=i;}
 const past=(a,b)=>floor[b-1]!==floor[a];
 const sizes=[];
 for(let t=1;t<=D;t++){
  const want=C[t]+1;if(want<B)throw Error("no large raw anchor");
  let S=new Map();
  const insert=(A,x,L,R)=>A.set(x.join(),{x,L,R});
  const grow=(A,{x,L,R},y,left)=>{
   if(composite.has(y))return;
   const old=left?L:R, other=left?R:L;
   const h=left?(x[0]-y)/2:(y-x.at(-1))/2;
   const side=[h];
   for(let n=1;n<=old.length;n++){
    const a=Math.abs(side[n-1]-old[n-1]);
    if(n<t&&a>C[n])return;
    side.push(a);
   }
   const apex=side.at(-1);
   if(apex<want)return;
   if(left)insert(A,[y,...x],side,[...other,apex]);
   else insert(A,[...x,y],[...other,apex],side);
  };
  for(const [a,b] of marks)for(let u=a;u+2*(B+1)<=b;u+=2)if(unit(u)&&!composite.has(u))
   for(let v=u+2*(B+1);v<=b;v+=2)if(unit(v)&&!past(u,v)&&!composite.has(v)){
    const h=(v-u)/2;
    if(h>=want&&h<=77)insert(S,[u,v],[h],[h]);
   }
  const counts=[S.size];
  for(let len=1;len<=t;len++){
   const A=new Map();
   for(const s of S.values()){
    const l=s.x[0],r=s.x.at(-1);
    for(let y=l-2;y>=Math.max(3,l-154);y-=2){if(past(y,l))break;if(unit(y))grow(A,s,y,true);}
    for(let y=r+2;y<=Math.min(N,r+154);y+=2){if(past(r,y))break;if(unit(y))grow(A,s,y,false);}
   }
   S=A;counts.push(S.size);
  }
  if(S.size)throw Error("survivor "+t+" "+S.values().next().value.x);
  sizes.push(counts);
 }
 return sizes;
}


const levels=verify(F);
for(const q of sharp){
 for(let i=0;i<q.length;i++){
  if(!prime(q[i]))throw Error("sharp prime");
  if(i)for(let z=q[i-1]+2;z<q[i];z+=2)if(prime(z))throw Error("sharp adjacency");
 }
 if(fold(q,0)!==61)throw Error("not sharp");
}
const stats={jumps:F.chain,divisors:F.tests.filter(x=>x[1]).length,extraPrimes:F.tests.filter(x=>!x[1]).length,peak:Math.max(...levels.flat())};
if(stats.jumps!==146302||stats.divisors!==120||stats.extraPrimes!==52||F.marks.length!==65)throw Error("statistics");
console.log(stats);

```
