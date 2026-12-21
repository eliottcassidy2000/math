# Rank-free sharp cap 57 through row 25

This extends the [row-18 two-diagonal certificate](https://github.com/eliottcassidy2000/math/blob/8bacde1217f096bba997cdc4901a5ffb967edb99/research/erdos-gilbreath-rank-free-through-row18-two-diagonals.md) on the same million-gap interval from 3 through 16,290,089. A single **157,203-jump unindexed prime chain**, wheel primes through **127**, **221 proper-divisor observations**, and **123 additional prime witnesses** verify all sharp caps through row 25:
```
77,74,73,72,72,71,70,70,70,70,67,66,65,64,64,63,62,61,61,61,60,59,59,58,58,57.
```
The fully supplied verifier never has more than **544 positioned candidate words** in any layer. No ranked gaps, indexed parity, or measured half-gaps are used for the upper bound. The separate local consecutive-prime word certifies each lower bound for sharpness.

## Arithmetic and exact search

The chain has ordinary jumps at most 116 and 112 marked transitions of length at most 154. For a forbidden apex T at depth at most 25, follow a parent of height at least T down to depth one. With positive raw gaps, that depth-one value requires a raw half-gap at least T+1, which is at least 59 here. So a hot raw ancestor must lie inside one of the 112 marked transitions. Enumerate those placed ancestors, grow one prime endpoint on either side, and require every intermediate apex on the selected ancestor path to remain at least T. The two-diagonal update checks all newly created proper-row cells, using already certified caps. Old checks remain valid. A genuine violating word would survive this enumeration. For each depth none do.

The extra arithmetic bank was constructed on partial words as well as on terminal words. When a large intermediate layer remained, each candidate with a composite endpoint or an internal skipped prime furnished a legitimate reusable witness choice. Choose checks covering those contradictions and continue the search under the enlarged bank. The **verifier does not consult a candidate's primality** to reject it except for the fixed wheel, explicit divisors, or fixed prime list supplying a skipped prime. It checks the whole budget at once; it need not reproduce the discovery procedure or assume its greedy choices are optimal.

An unindexed witness prime does not have to be consecutive with either of its chain neighbors. The published replay uses Eratosthenes to reproduce a deterministic chain and check explicit primality, not to extract or pass ranked gap arrays to the upper-bound test. For sharpness only it checks that the word starting at 4,652,353 and ending at 4,652,839 is consecutive.

## Standalone exact replay

```js
const F={"B":58,"D":25,"Q":[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127],"marks":[[1349533,1349651],[1357201,1357333],[1561919,1562051],[1671781,1671907],[1889831,1889957],[1895359,1895479],[2010733,2010881],[2898239,2898359],[3117299,3117421],[3826019,3826157],[3851459,3851587],[3933599,3933731],[4640599,4640717],[4652353,4652507],[4738651,4738777],[5518687,5518817],[5826001,5826127],[5888741,5888873],[6034247,6034393],[6084977,6085103],[6085441,6085561],[6158563,6158681],[6347059,6347177],[6371401,6371537],[6613631,6613753],[6726821,6726947],[6752623,6752747],[6808273,6808397],[6958667,6958801],[7129877,7130003],[7160227,7160347],[7230331,7230479],[7621259,7621399],[7743233,7743371],[7784039,7784159],[7803491,7803611],[7826899,7827019],[8001359,8001491],[8367397,8367517],[8421251,8421403],[8470927,8471053],[8648557,8648677],[8905199,8905321],[8917523,8917663],[9286663,9286799],[9452959,9453079],[9689767,9689891],[9707989,9708113],[9810653,9810781],[10052071,10052191],[10119427,10119553],[10152679,10152803],[10156049,10156187],[10270451,10270591],[10289207,10289329],[10343761,10343903],[10863973,10864093],[10873903,10874021],[10879081,10879199],[11067317,11067449],[11113933,11114087],[11188759,11188889],[11276561,11276687],[11296673,11296801],[11501881,11502019],[11521051,11521187],[11555783,11555909],[11630503,11630623],[11724001,11724127],[11962823,11962943],[11981443,11981587],[12109697,12109817],[12230233,12230353],[12415681,12415801],[12475513,12475649],[12703367,12703501],[12809359,12809491],[12819197,12819329],[13113811,13113929],[13210937,13211059],[13346903,13347031],[13354687,13354813],[13626257,13626407],[13674413,13674539],[13738717,13738849],[14001769,14001907],[14087179,14087317],[14246971,14247113],[14280961,14281087],[14411737,14411857],[14490947,14491073],[14518211,14518351],[14531899,14532019],[14723389,14723507],[14925917,14926049],[14982553,14982677],[14989687,14989811],[15014557,15014677],[15020737,15020857],[15203977,15204131],[15369317,15369439],[15429017,15429143],[15438323,15438457],[15611909,15612029],[15636469,15636587],[15641777,15641911],[15834461,15834587],[15856067,15856201],[15981419,15981541],[16012511,16012637],[16054279,16054397],[16179041,16179161]],"chain":157203,"tests":[[4652519,349],[11114099,191],[8421247,59],[11114111,1559],[13626253,73],[4652561,881],[11114137,47],[4652567,0],[4652537,701],[4652579,0],[7230259,967],[13626233,1543],[7230313,53],[8421509,0],[13626241,61],[15204139,103],[2010731,317],[4652581,0],[8421221,107],[2010907,97],[4652327,59],[15204143,1951],[8421401,401],[11114189,0],[13626427,881],[6034421,41],[4652617,0],[4652591,1217],[8421451,1259],[11114167,43],[6034423,163],[4652597,1667],[4652539,983],[4652563,59],[4652621,557],[11114177,73],[8421173,0],[8421437,733],[11114119,389],[13626409,2003],[2010719,131],[7230329,223],[2010917,941],[8421449,109],[11114153,53],[4652651,193],[6034417,487],[11113913,0],[15203983,43],[2010971,0],[7230493,43],[11114161,67],[4652341,601],[8421169,193],[11114263,0],[4652699,0],[2010919,859],[4652569,191],[11113867,233],[4652629,1979],[4652653,61],[4652689,0],[11113939,101],[15203957,0],[8421421,43],[14247137,1811],[11114287,0],[2010937,1009],[8421227,0],[11981591,199],[2010707,47],[11114197,107],[11114237,479],[13626187,157],[11114249,461],[11114261,61],[11114291,193],[6371543,2003],[11114269,71],[8421191,0],[13626247,53],[2010929,0],[7743227,2333],[2010653,0],[11114347,0],[12475651,1783],[10343917,1777],[11113889,59],[10156193,541],[8421211,1129],[11114149,197],[7230497,103],[6034403,0],[11114281,83],[13626421,739],[11114273,79],[11114353,0],[4652723,0],[15203807,0],[11114293,601],[4652719,0],[4652717,457],[2010727,0],[11113877,821],[15204151,37],[14087159,347],[15203953,0],[2010977,0],[7230337,211],[14001913,107],[8421433,617],[10270357,0],[11113871,1669],[2010661,53],[10156019,37],[11114339,43],[11114351,167],[4652657,137],[11114239,41],[8421019,227],[13626191,3511],[4652677,0],[10270619,461],[4652707,811],[10343533,53],[4652633,2153],[4652639,37],[4652737,0],[8421067,0],[8421157,1061],[8421071,0],[11114329,0],[8421163,37],[10270361,0],[3825923,0],[14246759,0],[6034459,0],[14246929,0],[3826159,181],[2010559,0],[10343911,137],[14247127,0],[3825947,0],[14518079,0],[10343681,113],[11501849,0],[7621447,137],[12475663,0],[7230499,353],[2010961,877],[10270399,409],[15203927,593],[11114231,47],[11981341,0],[9286831,0],[11114219,1291],[14518099,0],[8917361,0],[11114179,0],[11114227,499],[15203893,0],[11114317,313],[11114321,41],[4652503,691],[11114309,677],[11114371,0],[4652357,1237],[4652671,47],[11113897,127],[11114333,233],[11114357,97],[4652741,0],[2010623,1259],[11981401,2309],[7621459,2237],[6034409,283],[12703513,1459],[15203939,479],[14246951,643],[7743167,0],[11981579,2069],[10270373,1151],[14518349,907],[9286609,443],[11113901,0],[8421109,1783],[11114377,0],[4652771,0],[4652783,0],[4652761,211],[14087107,0],[14087173,241],[14087077,0],[12703519,1543],[7743217,0],[11501801,0],[9286891,839],[10343647,0],[10343687,0],[10343699,593],[10343573,0],[10343741,0],[9286661,991],[2010949,997],[2011019,0],[11502041,1249],[14247151,3671],[5518823,953],[6034453,1093],[14518139,3253],[8917661,1307],[15204157,1031],[7621421,0],[7230217,229],[10156009,1193],[8421139,457],[11114303,613],[11114113,0],[4652603,0],[4652749,0],[4652773,1471],[11114381,0],[11521043,691],[14518397,1213],[14518157,3433],[11981441,1523],[12475667,139],[11501761,0],[11501723,0],[14001749,211],[11501767,0],[1562087,0],[10270613,1747],[14087131,647],[11981621,191],[7230131,0],[9286861,557],[7230163,0],[2010643,1409],[7621153,863],[7230103,0],[3933469,0],[7230233,349],[15438463,293],[10270319,0],[10270367,1867],[15203891,0],[2010973,0],[10156031,1289],[10156207,227],[8917823,139],[14001899,1783],[7621517,0],[11188591,349],[11067227,461],[11724137,1277],[6034451,2083],[6034591,0],[8421121,173],[9286451,139],[4652513,0],[7743161,1657],[12703499,557],[12819013,1913],[4652807,0],[4652827,0],[4652779,661],[8917691,0],[8917681,0],[11981687,727],[11067293,2617],[6371551,167],[6371609,2207],[9286961,0],[9286843,0],[9286957,0],[9286919,0],[9286591,2633],[15641779,3413],[15641669,0],[9286859,0],[15641663,0],[14518373,0],[3851591,647],[15834593,457],[7621507,0],[7621541,0],[7621231,139],[3851453,677],[10156253,0],[7621247,1303],[11188733,1259],[7621483,0],[14001959,1381],[1562101,0],[12475679,1579],[12819133,1627],[1562129,0],[15438461,3023],[3933547,0],[7743221,0],[1357121,683],[3933739,233],[10270417,0],[7621469,2099],[3933491,0],[6034493,0],[10270313,0],[10270339,0],[3933521,971],[7621477,263],[6034537,0],[6034529,0],[15834421,1733],[10270411,0],[6085151,0],[6034519,1987],[7230173,0],[6726977,389],[1561897,1093],[7230221,0],[7230191,163],[8421229,0],[11521217,313],[14087083,2693],[11521001,269],[7743509,263],[8421167,0],[11520931,227],[3825961,337],[8421073,131],[10343623,0],[11501753,0],[10343653,0],[11501797,857],[2010739,991],[6958859,1381],[15203843,2297],[15203861,0],[11114251,1867],[11113943,181],[4652497,2029],[4652369,1511],[11114503,0]]};
const sharp=[[4652353,4652507,4652513,4652521,4652533,4652551,4652567,4652579,4652581,4652603,4652617,4652623,4652677,4652689,4652699,4652719,4652723,4652737,4652741,4652743,4652749,4652771,4652783,4652807,4652827,4652833,4652839]];
const N=16290089,bad=new Uint8Array(N+1),p=[];
for(let d=3;d*d<=N;d+=2)if(!bad[d])for(let x=d*d;x<=N;x+=d+d)bad[x]=1;
for(let d=3;d<=N;d+=2)if(!bad[d])p.push(d);
const prime=x=>x>=3&&x<=N&&(x&1)&&!bad[x];
const C=[77,74,73,72,72,71,70,70,70,70,67,66,65,64,64,63,62,61,61,61,60,59,59,58,58,57];
const Q=F.Q;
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
 for(let d=0;d<C.length;d++)if(fold(q.slice(0,d+2),0)!==C[d])throw Error("not sharp at "+d);
}
const stats={jumps:F.chain,divisors:F.tests.filter(x=>x[1]).length,extraPrimes:F.tests.filter(x=>!x[1]).length,peak:Math.max(...levels.flat())};
if(stats.jumps!==157203||stats.divisors!==221||stats.extraPrimes!==123||F.marks.length!==112)throw Error("statistics");
console.log(stats);
```

Archive links: [nonnested wheel alphabets](./gilbreath-wheel17-19-sharp-cap-alphabets-nonnested.md) motivate measuring the wheel separately from numerical caps; [robust cap witnesses](./shannon-gilbreath-wheel-robust-cap-witness-and-rank-tolerance.md) separate prime witnesses from rank metadata; [marked ancestry](../01-canon/theorems/THM-2538-anchored-transverse-gain-and-common-ancestry-arrival-boundary.md) is the analogue of selecting a hot ancestor before growing its surroundings. This remains a finite height bound, not a uniform bound, binary reset, or proof of the leading wall.
