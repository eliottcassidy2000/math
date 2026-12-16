# Fourteen shift-30 masks: one lie plus one erasure, and two fixed lies

Use the [recorded fourteen-row near-miss catalogue and its physical offsets](https://github.com/eliottcassidy2000/math/blob/a16ff0db3539f596cd6eda17f310aaeaaad5fcfc/research/ramanujan-gilbreath-fourteen-near-misses-one-lie-named-probe-budget.md), with a null all-zero row. Every offset can be queried at most once. Besides distinguishing the null, require a rejection to **name one tested offset whose report is 1 and whose true bit is 1 in every remaining candidate**. This is stronger than naming a queried offset whose observed value was false or erased.

| Fault allowance | Adaptive | Fixed |
| --- | ---: | ---: |
| One arbitrary wrong bit and one located erasure | **10** | **16** |
| Two arbitrary wrong bits, no erasure | at least 14 | **21** |

For the mixed adaptive bound, erase the first physical query. The remaining policy then solves the one-lie decision problem on no more than the original stock, which costs at least nine queries by the previous exact lower bound. The first erased query brings the total to at least ten. An attaining tree starts on the no-fault zero transcript with the physical order [648,600,40,28,190,586,184,108]. Exact replay over all rows, lie indices and erasure indices checks 1665 schedules reaching 405 distinct feasible transcripts; every rejection names a live true-positive report common to all compatible rows. An erased answer can change the later choice of probes; the erasure is not charged as a lie.

For fixed one lie with one erasure the true alternative must hit at least four bank positions. If it hit only three, erase one of them and the remaining two-bit distance can be split between the two rival fault descriptions; with fewer hits the same ambiguity is immediate. With two lies the analogous minimum distance from zero is five. These give exact four- and five-multicover lower bounds. The original multicover replay extended to those thresholds rejects 15 and 20 reads respectively (658,824 and 8,895,827 visited states in that ordering), and the banks below attain 16 and 21. They also pass the stronger naming test, which does not follow merely from weights: the exact replays check 3,802 mixed transcripts with an erasure and 3,468 two-lie transcripts, with at most two candidate rows surviving any of these transcripts.

For adaptive two lies, if an all-zero path has made only D−2 probes and some rival is still viable, let the rival supply any next two truthful reports. The null has both errors available and can imitate these reports. Thus the D−2 probes must already hit every rival at least three times. The prior exact triple-cover value is 12, giving D≥14. No matching adaptive two-lie upper is asserted here.

## Executable verification

Use the original physical column mask order, with the added null row as row 14. A decision-tree array is `[offset, zero, one, erased]` with the fourth branch present while erasure remains available. Leaf −1 accepts the null; −2 rejects. The check independently reconstructs the compatible rows from exactly what is observed, without trusting the search's internal candidate registers.

```js
const A=[[4,264],[10,322],[12,8],[16,4096],[18,64],[24,512],[28,8288],[30,330],[36,544],[40,5153],[52,1024],[54,1024],[58,1408],[64,2178],[70,40],[78,3],[82,66],[84,4096],[88,1088],[94,4],[100,1056],[102,72],[108,8704],[112,1],[114,50],[120,5250],[136,512],[138,1164],[144,195],[150,4100],[154,16],[156,8448],[162,1025],[168,8193],[180,779],[184,1238],[190,2060],[192,1032],[204,564],[208,4],[210,8224],[214,8192],[220,7],[226,36],[228,1040],[232,1],[234,8704],[238,1026],[246,260],[250,18],[252,130],[256,560],[264,528],[268,96],[276,516],[280,4114],[288,4768],[294,18],[298,24],[304,4129],[312,1153],[316,256],[322,2048],[324,1698],[336,4116],[340,566],[346,20],[352,1],[354,513],[358,16],[360,1],[364,112],[366,20],[372,2],[376,272],[378,1052],[382,2048],[388,561],[390,140],[394,8],[396,256],[400,392],[402,128],[406,48],[408,129],[414,78],[418,73],[420,401],[424,3],[432,64],[442,64],[444,202],[448,768],[456,4],[466,4384],[472,2048],[478,8192],[480,5],[484,2052],[486,8224],[498,8464],[502,1025],[504,12],[508,1024],[514,659],[516,260],[520,76],[522,11],[528,512],[532,1024],[534,1056],[540,1280],[544,4618],[556,8208],[562,1096],[564,4136],[568,14],[570,2308],[576,4],[582,2],[586,784],[588,2048],[592,130],[598,1024],[600,4238],[604,1408],[606,512],[616,4],[618,256],[624,2177],[628,256],[630,512],[634,8200],[640,8704],[642,66],[646,512],[648,2369],[652,1026],[654,1024],[658,648],[660,8196],[666,16]];
const pop=x=>x?1+pop(x&(x-1)):0,notify=()=>{};
const solve=function solve(k){
 // Removing a dominated probe is legitimate only if there are at least k different dominators
 // with no mutual deletion; this filter uses retained witnesses in decreasing size order.
 let B=[];for(let [o,m] of A.slice().sort((a,b)=>pop(b[1])-pop(a[1])))if(B.filter(([,n])=>(m&n)===m).length<k)B.push([o,m]);
 let M=B.map(x=>x[1]), O=B.map(x=>x[0]), by=Array.from({length:14},(_,j)=>M.map((m,i)=>m>>j&1?i:-1).filter(i=>i>=0));
 for(let D=4;D<23;D++){let nodes=0;const used=new Uint8Array(M.length), rem=Array(14).fill(k), route=[];
  function go(d,need){nodes++;if(!need)return route.slice();if(!d)return null;let target=-1,Bk=null,z=0;
   for(let j=0;j<14;j++)if(rem[j]){z|=1<<j;let L=by[j].filter(i=>!used[i]);if(L.length<rem[j])return null;if(!Bk||L.length<Bk.length){Bk=L;target=j;}}
   let hi=Array(d).fill(0);for(let i=0;i<M.length;i++)if(!used[i]){let v=pop(M[i]&z);for(let j=0;j<d;j++)if(v>hi[j]){[v,hi[j]]=[hi[j],v];}}if(need>hi.reduce((s,j)=>s+j,0))return null;
   Bk.sort((a,b)=>pop(M[b]&z)-pop(M[a]&z));const fixed=[];
   for(let i of Bk){used[i]=1;fixed.push(i);route.push(O[i]);let hit=M[i]&z;for(let j=0;j<14;j++)if(hit>>j&1)rem[j]--;let r=go(d-1,need-pop(hit));for(let j=0;j<14;j++)if(hit>>j&1)rem[j]++;route.pop();if(r)return r;}
   for(let i of fixed)used[i]=0;return null;
  }
  let r=go(D,14*k);if(r){notify(JSON.stringify({k,D,r,nodes,stock:B.length}));return {k,D,r,nodes,stock:B.length};}
 }
};
const banks = [[648,64,190,570,600,40,120,288,28,498,108,556,184,562,180,388],[648,64,190,570,624,600,40,120,288,544,28,498,108,156,168,184,30,364,388,324,378]];
if(solve(4).D!==16 || solve(5).D!==21)throw Error("wrong multicover bounds");
const T=[648,[600,[40,[28,[190,[586,[184,[108,-1,[234,-1,-2,[640,-1,-2]],[234,-1,[640,-1,-2]]],[120,[114,-1,-2,[154,-1,-2]],-2,[324,[114,-1,-2],-2]],[324,[498,-1,[556,-1,-2]],[120,[24,-1,-2],-2]]],[180,[204,[114,-1,-2,[154,-1,-2]],-2,[256,[114,-1,-2],-2]],-2,[376,[204,[24,-1,-2],-2],-2]],[324,[498,[204,-1,[256,-1,-2]],[556,[376,-1,-2],-2]],[184,[24,[36,-1,-2],-2],[58,[24,-2,-2],-2]]]],[484,[180,[114,-1,-2,[154,-1,-2]],-2,[298,[24,-1,-2],-2]],-2,[570,[180,[114,-1,-2],-2],-2]],[64,[586,[378,[108,-1,[234,-1,-2]],[138,[114,-1,-2],-2]],[180,[204,[114,-1,-2],-2],-2]],[624,[340,-1,-2],-2]]],[108,[210,[184,-1,-2,[364,-1,-2]],-2,[486,[184,-1,-2],-2]],-2,[210,[234,[184,-1,-2],-2],-2]],[64,[498,[108,[562,[204,-1,[340,-1,-2]],[30,[52,-1,-2],-2]],[234,[24,-1,-2],-2]],[108,[156,[114,[154,-1,-2],-2],-2],[24,-2,-2]]],[624,[108,[114,-1,-2],-2],-2]]],[288,[28,[162,[184,-1,-2,[228,-1,-2]],-2,[312,[184,-1,-2],-2]],[36,[52,-2,-2,[54,-2,-2]],-2,[52,-2,-2]],[168,[100,[184,-1,-2],-2],[52,-2,-2]]],[36,-2,-2,[100,-2,-2]],[304,[28,[204,[52,[54,-1,-2],-2],[24,[52,-2,-2],-2]],[36,[52,-2,-2],-2]],-2]],[190,[120,[28,[324,[498,[388,-1,[514,-1,-2]],[556,[376,-1,-2],-2]],[204,[24,[52,-1,-2],-2],-2]],[108,[210,[364,-1,-2],-2],[24,-2,-2]]],[288,[498,[184,[52,-1,-2],-2],[28,[52,-2,-2],-2]],[36,-2,-2]]],[484,[28,[378,[24,-1,-2],-2],-2],-2]]],[120,[288,[498,[414,[138,-1,-2,[190,-1,-2]],-2,[568,[138,-1,-2],-2]],[138,-2,-2,[184,[4,-2,-2],-2]],[556,[414,[138,-1,-2],-2],[138,-2,-2]]],[138,-2,-2,[204,-2,-2]],[544,[28,[138,[184,-1,-2],-2],[36,[94,-2,-2],-2]],[30,[138,-2,-2],-2]]],[324,-2,-2,[378,-2,[390,-2,-2]]],[288,[280,[634,[138,[184,-1,-2],-2],[4,[12,[28,-2,-2],-2],-2]],[30,[114,-2,-2],-2]],[138,[36,-2,-2],-2]]],[64,[40,[288,[498,[414,[378,[108,-1,[234,-1,-2]],[138,[114,-1,-2],-2]],[30,[138,[94,-1,-2],-2],-2]],[156,[556,[378,-1,-2],-2],-2]],[336,[28,[658,[24,-1,-2],-2],[24,-2,-2]],[150,[24,-2,-2],-2]]],[288,[304,[498,[138,[52,-1,-2],-2],[28,[52,-2,-2],-2]],-2],[36,-2,-2]]],[190,[120,[28,[514,-1,-2],-2],-2],[30,[58,-2,-2],-2]]]],[64,[190,[40,[498,[10,[144,[24,-1,-2,[36,-1,-2]],-2,[418,[24,-1,-2],-2]],-2,[30,[144,[24,-1,-2],-2],-2]],[10,-2,-2,[28,-2,[4,-2,-2]]],[28,[10,[180,[114,-1,-2],-2],-2],[4,-2,-2]]],[304,[10,-2,-2,[30,-2,-2]],-2,[466,[10,-2,-2],[180,-2,-2]]],[288,[498,[10,[88,[78,[112,-1,-2],-2],[18,[52,-2,-2],-2]],-2],[10,[156,[78,-2,-2],-2],-2]],[180,[10,-2,-2],-2]]],[30,[40,-2,-2,[78,-2,-2]],-2,[180,[10,-2,-2],-2]],[570,[40,[498,[418,[10,[24,-1,-2],-2],-2],[10,-2,-2]],[28,-2,[10,-2,-2]]],[10,[180,-2,-2],-2]]],[10,[40,-2,-2,[58,-2,-2]],[82,-2,-2,[144,-2,-2]],[30,[40,-2,-2],[82,-2,-2]]],[190,[624,[40,[498,[10,[18,[24,-1,-2],-2],-2],[10,-2,-2]],[304,[4,[10,-2,-2],-2],-2]],[10,-2,-2]],[30,[40,-2,-2],[4,-2,-2]]]],[64,[190,[40,[498,[28,[180,[184,[288,-1,[544,-1,-2]],[144,[378,-1,-2],-2]],[30,[354,[24,-1,-2],-2],-2]],[108,[268,[10,-1,-2],-2],[10,-2,-2]]],[28,[108,[376,[420,-1,-2],-2],[156,[24,-2,-2],-2]],[10,-2,[4,-2,-2]]]],[288,[304,[498,[88,[162,-1,-2],-2],[58,-2,-2]],-2],[36,-2,-2]]],[570,[40,[28,[204,[4,[12,-1,-2],-2],[138,-2,-2]],[4,-2,-2]],[70,-2,-2]],[4,-2,[10,-2,-2]]]],[190,[624,[120,[28,[180,[114,-1,-2],-2],-2],-2],[78,-2,[10,-2,-2]]],[30,[58,-2,-2],[4,-2,-2]]]]];
const M=new Map(A);
function check(tree,t,e,D){
 let reports=new Map();
 for(let row=0;row<15;row++){
  let faults=[0];for(let i=1;i<=D;i++){faults.push(1<<i);if(t===2)for(let j=1;j<i;j++)faults.push((1<<i)|(1<<j));}
  for(let missing=0;missing<=e*D;missing++)for(let F of faults){
   if(missing&&(F>>missing&1))continue;
   let S=[],w="",u=tree;
   while(Array.isArray(u)){
    const [o,a,b,c]=u;if(S.includes(o))throw Error("repeat");S.push(o);let i=S.length;
    let v=(M.get(o)>>row&1)^(F>>i&1), z=(missing===i)?"?":String(v);
    w+=z;u=z==="?"?c:v?b:a;
   }
   if(S.length>D||![-1,-2,-3].includes(u))throw Error("illegal tree");
   if(!reports.has(w))reports.set(w,[u,S,0]);
   reports.get(w)[2]|=1<<row;
  }
 }
 for(let [w,[u,S,R]] of reports){
  let isNull=!!(R>>14&1), accept=u===-1||(u===-3&&isNull);
  if(accept){if(R!==1<<14)throw Error("mixed accept");}
  else if(isNull||!S.some((o,j)=>w[j]==="1"&&((M.get(o)&R)===R)))throw Error("uncertified positive");
 }
 return reports.size
}
function fixed(B,e){
 const build=(i,r)=>i===B.length?-3:r?[B[i],build(i+1,r),build(i+1,r),build(i+1,r-1)]:[B[i],build(i+1,r),build(i+1,r)];
 // Share subtrees: the stock order is fixed, only the ability to erase changes.
 const F=[-3,-3];for(let i=B.length-1;i>=0;i--){let [x,y]=F;F[0]=[B[i],x,x];F[1]=[B[i],y,y,x];}
 return F[e];
}
console.log(check(T,1,1,10),check(fixed(banks[0],1),1,1,16),check(fixed(banks[1],0),2,0,21));
```

The result is for the recorded mask catalogue, including its stated distinction between certified and probable-prime rows. It is not a guarantee of recognizing newly found extra primes, altering a start while preserving its endpoints, or proving that shift 30 is realized by consecutive primes.
