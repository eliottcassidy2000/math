# Two-erasure fifth-grid sharp-margin bank: 61–62 reads

**Exact outcome:** [Heraclitus's independent overlap certificate](https://github.com/eliottcassidy2000/math/blob/eb69999dfc1ae80a25bce67dd24f8724ae97b00c/research/heraclitus-fifth-grid-two-erasure-optimum-sixty-two.md) rules out 61. The optimum is 62. The fractional packing here is a shorter independent certificate for 61 as a lower bound, not the exclusion of 61.

In the normalized nine-mover /512 family with all four earlier tests blocked, the full grid's sharp guaranteed separation after two erased sign pairs is 36/512, by the [erasure-margin census](https://github.com/eliottcassidy2000/math/blob/32ebc74272acf3a228439b706f9e4c73df49fcf1/research/lonely-runner-fifth-grid-erasure-margin-curve-and-matching-bank.md). This note prices a fixed sub-bank at that margin. **At least 61 and at most 62 normalized sign pairs suffice.** Exact optimum within the bracket is not claimed.

For every speed tuple in the family a fixed bank must contain at least three of its good sign pairs at margin 36. The supports of cardinality three force a union F of 24 names. After including F, a support S needs 3−|S∩F| more reads in S outside F. Assign integer numerators w (denominator 9) to 32 actual residual constraints. Every name has total weight at most 9 and the weighted sum of their deficits is 327. Summing these witnessed inequalities gives 9|B outside F|≥327, so at least 37 extra names and at least 61 in all. Unlike the one-erasure argument, the fractional packing uses mixed deficits and need not be a matching.

The 62-name bank printed in the replay was found by deleting names while preserving every deficit. The fractional witness was searched for numerically but the replay checks it using only small integers and exact bitsets; no numerical LP result is part of the proof. It checks all 188,396 distinct support masks. This assumes the named normalization, not a common absolute bank over dilations. Related mechanisms: [odd-cycle endpoint reads on actual primes](https://github.com/eliottcassidy2000/math/blob/cc63d1920bbff9ef34f81092d04b2a7dafefd8c9/research/ramanujan-gilbreath-two-endpoint-prime-valuation-addresses.md) distinguish joint support from repeated hits, and the [weighted completion tensor](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/recursive-completion-profile-tensor.md) shows why individual safe-time marginals cannot replace the full support constraint. Neither this bank nor the actual-prime endpoint construction proves its global conjecture.

## Exact replay

The normalized speed/support generator below is from Erdős's erasure-margin note; the bank and fractional certificate are new.

```js
const base=[1,11,15,27,28,29,44,46,51,52,55,57];
const mod=(v,m)=>((v%m)+m)%m;
const canonical=(v,m)=>Math.min(mod(v,m),mod(-v,m));
const inv=(a,m)=>{for(let i=1;i<m;i+=2)if(a*i%m===1)return i;throw Error("inv");};
function safe(V,a,m){return V.every(v=>16*canonical(v*a,m)>=m);}
function seed(){
 const W=[];
 for(let mask=0;mask<4096;mask++){
  const V=base.map((v,i)=>v+128*(mask>>i&1)),H=new Set();
  for(let a=1;a<128;a+=2)if(safe(V,a,256))H.add(canonical(a,32));
  if(H.size===3)W.push([...V,...[...H].map(a=>8*inv(a,32))].map(v=>canonical(v,256)));
 }
 return W;
}
function margin(n){
 const S=seed(), A=Array.from({length:128},(_,i)=>2*i+1), bit=i=>1n<<BigInt(i);
 const M=Array.from({length:512},(_,v)=>A.reduce((a,t,i)=>canonical(v*t,512)>=n?a|bit(i):a,0n));
 const pool=new Set;
 for(const V of S){function f(i,x){if(i===15){pool.add(x);return;}f(i+1,x&M[V[i]]);f(i+1,x&M[V[i]+256]);}f(0,(1n<<128n)-1n);}
 const freq=Array(129).fill(0),pop=v=>{let c=0;for(;v;v&=v-1n)c++;return c;};
 for(const s of pool)freq[pop(s)]++;
 const words=s=>[0,32,64,96].map(k=>Number(s>>BigInt(k)&0xffffffffn)).join(",");
 return {pool:[...pool],min:freq.findIndex(x=>x),freq};
}
const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
const pts=x=>Array.from({length:128},(_,i)=>i).filter(i=>x>>BigInt(i)&1n).map(i=>2*i+1);

const Q=margin(36).pool;
let F=0n;for(const v of Q)if(pop(v)===3)F|=v;
if(Q.length!==188396||pop(F)!==24||Q.some(v=>pop(v)<3))throw Error("board");
const bank=[7,13,15,25,29,37,39,41,47,49,53,55,57,59,63,65,69,71,73,75,79,81,87,89,91,99,103,113,115,121,135,141,143,153,155,157,165,167,169,175,177,181,183,185,187,191,193,197,199,201,203,207,209,215,217,219,227,229,231,241,243,249];
const B=bank.reduce((a,x)=>a|(1n<<BigInt((x-1)/2)),0n);
if(pop(B)!==62||Q.some(v=>pop(v&B)<3))throw Error("upper witness");
const cert=[["167330517543254185426948429185024",3,2],["20282409603652246884699554709504",1,9],["1329227995939658377814479594642735104",1,4],["21433801432031768459797260888170299392",2,9],["17592186046464",1,9],["77673483910310293487485440",2,9],["20769187434139310586179579354816512",2,9],["10633823966279327278379488661014052864",1,1],["170141183460469250622306156701219291136",2,9],["2361183241434830995456",1,3],["36028797035741216",1,9],["10633823966279478098957909410401222656",1,1],["86399819726019534136824188500464107538",1,4],["309485010109575444876493056",1,9],["19342813113834341707808768",2,2],["37778931862957162233856",1,9],["332307632773946933980446920747778048",2,9],["11723237702670822664577009349296128",2,9],["5070602400915223458066998493184",2,2],["5070776486230942112862849466384",3,5],["39614081275578912870481527816",2,9],["79228162661847297382475104257",2,9],["10633986226175126216236548093340811264",3,7],["295147905179361214464",1,4],["2697836320780021923970",1,2],["5316922124344470039816923084392235008",1,9],["83076749746228648613404974665170944",1,8],["9444732965773654507520",2,9],["324518553658426731286755647946752",1,9],["664613997892458526747714438601637888",1,9],["1329227995794738395189301822231674880",2,1],["151115728577728553681024",2,7]];
const valid=new Set(Q.map(v=>(v&~F).toString()+":"+(3-pop(v&F))));
const load=Array(128).fill(0);
let score=0;
for(const [x,d,w] of cert){
 if(!valid.has(x+":"+d)||w<=0)throw Error("missing witness");
 score+=w*d;
 for(let t=BigInt(x);t;t&=t-1n)load[(t&-t).toString(2).length-1]+=w;
}
if(score!==327||load.some(v=>v>9))throw Error("packing");
console.log("61 <= bank <= 62");

```
