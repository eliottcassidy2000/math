# Joint /512 margin banks through six erasures

The [joint sharp-margin ladder through four erasures](https://github.com/eliottcassidy2000/abstract-structures/blob/72f324c8cd559eb4ed332cc2821dda8a643360c1/research/lonely-runner-fifth-grid-simultaneous-sharp-margins-four-erasures.md) continues with exact costs **87** and **89**. One fixed normalized time bank must simultaneously meet every earlier sharp margin. For zero through six erased sign pairs the requested numerator margins are 41,38,36,35,33,31,30 over 512, as in the [full-grid erasure frontier](https://github.com/eliottcassidy2000/math/blob/1f56171eea3e2121ef6215d3b3e089ecc386d40c/research/lonely-runner-fifth-grid-complete-erasure-frontier-and-pair-packing.md). The joint fixed-bank costs through six are therefore **50, 56, 70, 75, 85, 87, 89**.

At five erasures, the forced union stays at 64 names, and the optimum adds 23. At six erasures, 76 names are forced, but the optimum adds only 13. The sixth constraint therefore forces twelve more individual names while increasing the total optimum by only two: many names had already been needed in some cover, but not individually forced.

Given an actual support S at level k, the bank must take at least k+1 names of S. Force every support of size exactly k+1, then subtract the forced names from each residual quota. A separate safe reduction: demand (A,a) implies demand (B,b) when a−|A∖B|≥b, since at most |A∖B| chosen names in A can fail to count inside B. That removes most residuals without assuming arbitrary completion masks. It reduces the two instances from 4002 and 478 distinct residual masks to 184 and 90 retained constraints. The replay checks the upper banks against all literal supports, checks exact disjoint packs for the lower search, and exhausts the next smaller caps on the reduced instances. It uses the six verified seeds and all 196,608 consistent speed lifts per threshold.

The result concerns normalized time names, not the marginal minimum at just one erasure/margin pair, not the unnormalized bank, and not a universal guarantee for arbitrary speeds.

```js
const seeds=[[127,11,15,27,100,29,84,46,51,76,73,57,40,8,24],[1,11,113,27,100,29,84,46,77,76,73,57,8,40,24],[1,117,113,27,100,29,84,46,77,76,73,57,8,40,24],[127,11,15,101,100,99,84,46,51,76,55,71,40,24,8],[127,117,15,101,100,99,84,46,51,76,55,71,40,24,8],[1,117,113,101,100,99,84,46,77,76,55,71,40,24,8]];
const bits=Array.from({length:128},(_,i)=>1n<<BigInt(i)),all=(1n<<128n)-1n;
const pc=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
const times=x=>bits.flatMap((b,i)=>x&b?[2*i+1]:[]);
function G(d){
 const good=Array.from({length:512},(_,v)=>bits.reduce((m,b,i)=>{let x=v*(2*i+1)%512;return Math.min(x,512-x)>=d?m|b:m},0n));
 const map=new Map;
 for(let j=0;j<seeds.length;j++){
  function go(i,x,w){if(i===15){map.set(x,[j,w]);return;}for(let b=0;b<2;b++)go(i+1,x&good[seeds[j][i]+256*b],w|(b<<i));}
  go(0,all,0);
 }
 return {good,map};
}


const ladder=[[41,1],[38,2],[36,3],[35,4],[33,5],[31,6],[30,7]].map(([t,d])=>[d,[...G(t).map.keys()]]);
const banks=["296720212920307026949025813686680059131","296740981478248807398651517748563967227"].map(BigInt);
const packs=[[["1032",1],["9223372041149743104",1],["618970019642690137483116544",1],["151115728577728553680896",1],["2199023255556",1],["73786976294842400768",1],["18446744073709551872",1],["40564819207303358862293012054016",1],["36028797018963969",1],["21433801432031768450573959215764733952",2],["18890618852983187832832",2],["5070602400912917606261690728448",1],["42535295865194679185377162196152221696",1],["20769187434139310514121985316888576",1],["170141183460469236454053786585529319424",1],["1298074214633854490092413013458944",2],["332307637723289239482173613018185728",1],["34628174336",1]],[["39614081275578912870481526784",1],["664613997892457945675275566994948096",1],["170141183460469236454053786585529319424",1],["1298074214633706916139823337046016",1],["5070602400912917606261690728448",1],["618970019642690137483116544",1],["2417851639229258349413376",1],["166153499473114484113046251279220736",1],["36028797018963969",1],["18889465931478580985856",1],["4951760157159535498374414336",1],["633825309558847666522001768448",1]]].map(P=>P.map(([v,d])=>[BigInt(v),d]));
for(let j=0;j<2;j++){
 const L=ladder.slice(0,6+j);let F=0n;
 for(const [d,S] of L)for(const v of S)if(pc(v)===d)F|=v;
 const W=banks[j],best=[87,89][j];
 if(pc(F)!==[64,76][j]||pc(W)!==best||L.some(([d,S])=>S.some(v=>pc(v&W)<d)))throw Error('upper/forced');
 const R=new Map;
 for(const [d,S] of L)for(let v of S){const h=d-pc(v&F);if(h>0){v&=~F;R.set(v,Math.max(h,R.get(v)??0));}}
 const C=[...R].sort((a,b)=>pc(a[0])-a[1]-(pc(b[0])-b[1])||pc(a[0])-pc(b[0]));
 const A=[];
 for(const [v,d] of C)if(!A.some(([w,h])=>h>=d&&pc(w&~v)<=h-d))A.push([v,d]);
 if(A.length!==[184,90][j])throw Error('reduction');
 const P=packs[j];let used0=0n;for(const [v,d] of P){if((used0&v)||!A.some(([w,h])=>v===w&&d===h))throw Error('pack');used0|=v;}
 const cap=best-pc(F)-1;
 function feasible(Y,N){
  const budget=cap-pc(Y);
  if(budget<0)return false;
  let branch=0n,slack=Infinity;
  for(let [v,d] of A){
   d-=pc(v&Y);if(d<=0)continue;
   v&=~(Y|N);const s=pc(v)-d;
   if(s<0||d>budget)return false;
   if(s===0)return feasible(Y|v,N);
   if(s<slack){slack=s;branch=v;}
  }
  if(!branch)return true;
  let used=0n,lb=0;
  for(let [v,d] of P){
   d-=pc(v&Y);if(d<=0)continue;
   v&=~(Y|N);if(v&used)continue;used|=v;lb+=d;
   if(lb>budget)return false;
  }
  let prior=0n;
  for(let v=branch;v;v&=v-1n){const b=v&-v;if(feasible(Y|b,N|prior))return true;prior|=b;}
  return false;
 }
 if(feasible(0n,0n))throw Error('lower');
}

```
