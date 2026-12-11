# The bare infinite Rule 30 tournament reads its clock modulo 256

In the [one-vertex delayed tournament](euclid_rule30_one_vertex_delayed_tournament_20261211.md), all labels 0 through 23 and all chronological residue classes modulo 256 are intrinsic. This extends the [mod-4 anchors](euclid_rule30_bare_tower_clock_anchors_20261211.md) and [Weil's mod-8 refinement](https://github.com/eliottcassidy2000/math/commit/69415f9b9035d5f70bbb41eec016c75d5fb587fc). It still does not establish rigidity.

## 8 to 32: distinguish an equivalence pair, not a finite degree

Work in the known class of vertices v=1 mod 8. Two vertices have only finitely many differences between their out-neighborhoods restricted to this class exactly when their right-rim bit traces agree on every time t=0 mod 8. Indeed at sufficiently late v the edges are precisely the bit reads at t=v-1, and the traces repeat with dyadic periods. Among the as yet unnamed vertices, the only equivalent pair is {7,8}. As they already have different mod-8 marks, both labels are now intrinsic.

The finite proof of this global uniqueness uses the narrow left rim. Write i=2s-g, g=0 or 1. At time s+j its bit is A_(s+j)(2j+g); earlier times before s give zero. On phase t=0 mod 8, all nonzero traces except the known zero traces 1 through 5 have first hit no more than 54 steps after s. Two equivalent traces must therefore have first hit at the same time, and |s-s'|<=54. The exact 1024-bit left prefix has preperiod 1298 and period 16. For s,s'>=1298, shifting both back by multiples of 16 leaves the complete finite comparison unchanged, so only one period of smaller s needs checking. For pairs touching the earlier head, the same difference bound gives a finite range for the other s. Compare the next 50 sampled phase times after the first hit, all inside the 1024-bit prefix. Exactly one unexcluded pair remains, and the full finite right register verifies that 7,8 really agree on that phase.

The new anchors determine the receiving class 7 mod 16 up to finitely many initial vertices. In it the vertices with finite outdegree into the class are precisely {1,2,4,5,6}. This makes 6 intrinsic. Now we have every vertex through 8, whose spokes distinguish the 32 pure phases of their right bank.

## 32 to 64 to 256

With the mod-32 clocks, five finite-degree tests into classes 11,26,24,23,7 (in order) recover vertices 10,11,12,13,14. The spokes from these and the previous anchors decode all 64 candidate phases except for a single collision between time phases 27 and 59. In particular receiving class 1 mod 64 is intrinsic up to finite error. Among source vertices equal to 9 mod 32, only vertex 9 has finite outdegree into that class, so it too is recovered. The full bank through 14 decodes all 64 phases.

Now use only within-source-class tests: the unique finite-degree vertices within their own respective mod-64 classes for the receiving classes shown are (17,2),(18,2),(19,48),(20,29),(21,7),(22,5),(23,4). The bank through 14 together with 17 through 23 distinguishes all 256 phases. At unnamed vertices 15 and 16 a spoke may point to a newer anchor and fail the usual chronological interpretation. Both have signatures absent from the table among phases in their known mod-64 class. They are thus separately intrinsic, after which the bank recovers the clock modulo 256 everywhere.

## Witness mechanism and replay

For a fixed receiving class r mod P, to prove infinite outdegree it is enough to find one future-phase hit, not necessarily chronologically after i (pure periodicity moves it to an arbitrarily late time). Use the same left-prefix test over s<1298+max(16,P) and j<512, then shift any larger s back by max(16,P). This applies also with a source residue restriction in the tests below, because both 2max(16,P) and max(16,P) have the required divisibilities. Any candidates left behind must be checked in the right register; in this certificate all candidates are within the first 24 addresses. Both small register checks are exact.

```js
function phasePairs(P,r,W,Q){
let M=(1n<<BigInt(W))-1n,x=1n,X=[],seen=new Map();while(!seen.has(x)){seen.set(x,X.length);X.push(x);x=((x<<2n)^((x<<1n)|x))&M;}
const pre=seen.get(x),p=X.length-pre,L=Math.max(P,p), get=t=>X[t<X.length?t:pre+(t-pre)%p];
const phase=(r+P-1)%P, bit=(x,i)=>Number(x>>BigInt(i)&1n),first=(s,g)=>{
 let j=(phase-s+P*((s/P|0)+2))%P;
 for(;2*j+g<W;j+=P)if(bit(get(s+j),2*j+g))return j;
 return -1;
};let D=0,bad=[];
for(let s=1;s<pre+L;s++)for(let g=0;g<=1;g++){const j=first(s,g);if(j<0)bad.push(2*s-g);D=Math.max(D,j);}
let groups=new Map();for(let s=1;s<pre+L+D;s++)for(let g=0;g<=1;g++){const j=first(s,g);if(j<0)continue;const t=s+j, a=groups.get(t)??[];a.push([s,g]);groups.set(t,a);}
let pairs=[],uncertain=0;
for(let [t,a] of groups)for(let v=0;v<a.length;v++)for(let u=v+1;u<a.length;u++){
 let [s,g]=a[v],[z,h]=a[u];if(Math.min(s,z)>=pre+L)continue;
 let eq=true;for(let q=1;q<=Q;q++){const tau=t+q*P,b=2*(tau-s)+g,c=2*(tau-z)+h;if(Math.max(b,c)>=W){uncertain++;break;}if(bit(get(tau),b)!==bit(get(tau),c)){eq=false;break;}}
 if(eq)pairs.push([2*s-g,2*z-h]);
}
return {P,r,W,Q,pre,p,L,D,bad,uncertain,pairs};
}
function missing(P,w){
let M=(1n<<BigInt(w))-1n,x=1n,X=[],m=new Map();while(!m.has(x)){m.set(x,X.length);X.push(x);x=((x<<2n)^((x<<1n)|x))&M;}let pre=m.get(x),p=X.length-pre, get=i=>X[i<X.length?i:pre+(i-pre)%p];const bit=(x,i)=>Number(x>>BigInt(i)&1n);
const ans=Array.from({length:P},()=>[]),bad=Array.from({length:P},()=>[]);let jMax=0;
for(let s=1;s<pre+Math.max(p,P);s++)for(let g=0;g<=1;g++){let i=2*s-g,v=0n;for(let j=0;j<w/2;j++)if(bit(get(s+j),2*j+g)){v|=1n<<BigInt((s+j+1)%P);jMax=Math.max(jMax,j);if(v===(1n<<BigInt(P))-1n)break;}
 for(let r=0;r<P;r++)if(!bit(v,r))(s>=pre?bad:ans)[r].push(i);}
return {P,w,pre,p,jMax,ans,bad};}
const c=phasePairs(8,1,1024,50);
if(c.D!==54||c.uncertain||JSON.stringify(c.pairs)!=="[[8,7]]")
 throw Error("pair scan");
const certs=[[8,2,[3,4,5],null],[16,7,[1,2,4,5,6],null],[32,11,[1,2,5,10],null],[32,26,[3,4,5,11],null],[32,24,[6,12],null],[32,23,[1,2,4,5,6,8,13],null],[32,7,[1,2,4,5,6,7,14],null],[64,1,[9],[32,9]],[64,2,[17],[64,17]],[64,2,[18],[64,18]],[64,48,[19],[64,19]],[64,29,[20],[64,20]],[64,7,[21],[64,21]],[64,5,[22],[64,22]],[64,4,[23],[64,23]]];
let M=(1n<<24n)-1n,x=1n,R=[];
do{R.push(x);x=(x^((x<<1n)|(x<<2n)))&M;}while(x!==1n);
if(R.length!==256||R.some((x,t)=>!(t%8)&&((x>>7n^x>>8n)&1n)))
 throw Error("right bank");
const cache=new Map();
for(const [P,r,want,guard] of certs){
 if(!cache.has(P))cache.set(P,missing(P,1024));
 const V=cache.get(P), filter=i=>!guard||i%guard[0]===guard[1];
 const a=V.ans[r].filter(filter).sort((a,b)=>a-b);
 if(V.bad[r].some(filter)||a.join()!==want.join()||
    a.some(i=>R.some((x,t)=>(t+1)%P===r&&(x>>BigInt(i)&1n))))
  throw Error(JSON.stringify([P,r,want,a]));
}
const bits=(A,t)=>A.map(i=>Number(R[t]>>BigInt(i)&1n)).join("");
const range=(a,b)=>Array.from({length:b-a+1},(_,i)=>a+i);
const A8=[1,2,3,4,5,7,8], A32=range(1,8), A64=range(1,14),
      almost=A64.filter(i=>i!==9), A256=A64.concat(range(17,23));
function classRecognized(A,r,P,N){
 const B=range(0,N-1).map(t=>[(t+1)%P===r,bits(A,t)]);
 return !B.some(([yes,k])=>yes&&B.some(([no,l])=>!no&&k===l));
}
if(!classRecognized(A8,7,16,32)||!classRecognized(almost,1,64,64))
 throw Error("receiving classes");
for(const [A,P] of [[A32,32],[A64,64],[A256,256]]){
 const u=range(0,P-1).map(t=>bits(A,t));
 if(new Set(u).size!==P||R.some((_,t)=>bits(A,t)!==u[t%P]))throw Error("phase injectivity");
}
for(const j of [15,16]){
 const k=A256.map(i=>i<j?Number(R[j-1]>>BigInt(i)&1n):1-Number(R[i-1]>>BigInt(j)&1n)).join("");
 if(R.some((_,t)=>(t+1)%64===j%64&&bits(A256,t)===k))throw Error("early vertex");
}
console.log("exact checks passed for modulo 256 and anchors 0..23");
```
