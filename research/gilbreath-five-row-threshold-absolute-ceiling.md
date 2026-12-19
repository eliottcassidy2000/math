# Exact ceiling for the five-row Gilbreath threshold channel

In the [finite 8,192-gap, five-row, cap-36 model](https://github.com/eliottcassidy2000/math/blob/02d759fe9766bcb84522f5976cf9bc37071f72a1/research/gilbreath-five-row-upper-threshold-all-8192-cuts.md), let d(D) be the best Hamming separation of the true tape from all bad complete tapes using any subset of distinct upper-threshold cuts no later than D. Then for every 1≤D≤8192,

    d(D) = min(1112, max(0,D−44)).

Thus a bank detects t unflagged errors and e flagged erasures, in the sense of distinguishing the actual report's error ball from every bad tape's error ball, exactly when 2t+e≤1111. Its earliest deadline is D=45+2t+e. The least number of physical reads at that earliest deadline is D−44+R(D), where

    R(D) = 0             for D≤203
           1             for 204≤D≤1115
           D−1114        for 1116≤D≤1156.

The last attainable distance, **1112**, first occurs at **cut 1156**, where it costs **1154** reads (all cuts 3 through 1156). The remaining 7,036 addresses cannot raise the distance. Only the threshold channel can fail here; the baseline colors are held exact. This does not prove infinite Gilbreath.

## A full bad tape that agrees at every cut after 1114

Prescribe the first two actual half-gaps, and enforce every threshold 1115 through 8192 on the same bad tape. The min-plus scan leaves **one shallow state** at both cuts 1115 and 1156, and **34** at the end. In particular a complete bad tape passes the entire requested suffix and also cuts 1 and 2. That single tape caps distance at 1114−2=1112, regardless of the bank. The third actual half-gap cannot also be prescribed: with all three prescribed, no bad complete tape agrees at any of the 43 exceptional late addresses up to 1156 (cut 204 and cuts 1115 through 1156). The bad tape therefore disagrees precisely on 3,…,1114: the early comparisons are nested, cuts 45,…,1114 except 204 work individually, and cut 204 cannot agree jointly with 1115.

## Exact overlap and sharp cost

Let L_D(x) count late cuts 45,…,D passed by a bad complete tape. By the single-cut census only the 43 exceptions mentioned above can contribute for D≤1156. The calculation gives max L_1115=1, so cuts 204 and 1115 cannot jointly pass. The full bad tape constructed above passes every consecutive cut from 1115 on. This proves max L_D=R(D) throughout the stated range, including the single hole at 204.

Write J(x) for the longest true prefix up to 44 gaps. By positivity and least-residue representatives, x fails exactly 44−J(x) of the early cuts. For J(x)≥3 the calculation gives L_D(x)=0; for J(x)≤2 it gives L_D(x)≤42≤44−J(x). Thus the full bank has distance at least D−44 through 1156. The old full bad witness matching cut 44 bounds it above by D−44. After 1156 monotonicity and the all-suffix witness prove the plateau. For minimal reads, use [Euler's strongest-early-cuts argument](https://github.com/eliottcassidy2000/math/blob/e2403cabcfdf08364366c712a9f055999fb1dfc1/research/euler-gilbreath-threshold-earliest-deadline-bank-reduction.md): every late coordinate is compulsory, and R(D) strongest early cuts are necessary and sufficient. This resolves the residual bank count in the [previous paired-cut theorem](https://github.com/eliottcassidy2000/math/blob/fc3f539fcd8ea8e7a970422b7ee0a6bfcc1ee6dd/research/gilbreath-threshold-disjoint-pair-deadlines.md).

## Replay and why it is exact

Keep the settled bad flag until append 91, then project onto the six low slots as before. At each state and each count q retain only the least running sum among histories with q **selected** successful late cuts. A history can leave a passing cut unselected. Thus a smaller running sum dominates under every possible future continuation, even when it would pass more tests. Backward suffix reachability discards states that do not admit a full measured tape. For the universal late-pass witness a single objective suffices and every requested threshold is enforced; surviving at append 8192 is itself a full-suffix certificate.

Archive lenses: [one-unit Vandermonde Smith carry](https://github.com/eliottcassidy2000/math/commit/e89af5ec9fe113a652735599f5f2b884fe56a005) suggested locating the first decisive missing prefix digit; [rooted tournament Burnside fibers](https://github.com/eliottcassidy2000/math/commit/a1e827f618dd6850052af16d097fe3044eed9bb3) distinguished two individually visible events from the marked family that realizes them together; [guarded ternary Ferrers slots](https://github.com/eliottcassidy2000/math/commit/e902889af448c3e84dd6b3887a47cc4b0d78702b) suggested carrying the same named history through the whole suffix instead of pooling unrelated local witnesses. These are methodological analogies, not arithmetic equivalences.

Run under Node:

~~~js

function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const N=8192, D=100, actual=primePanel();
const step=(old,u)=>{
 const d=[u]; for(let j=0;j<Math.min(old.length,D);j++) d.push(Math.abs(d[j]-old[j]));
 return d;
};


const H=5,cut=91,lim=Array.from({length:H+1},(_,i)=>64**i),colors=[[]],pref=[0];
for(let i=1;i<=N;i++){colors.push(step(colors[i-1],actual[i-1]).slice(0,H+1));pref.push(pref.at(-1)+actual[i-1]);}
const trueD=[[]];for(let i=1;i<=cut;i++)trueD.push(step(trueD[i-1],actual[i-1]));
const ch=a=>String.fromCharCode(...a), pack=a=>a.slice(0,H+1).reduce((s,x,j)=>s+x*lim[j],0);
function arcs(a,n,out){
 const c=colors[n];
 src:for(let u=(c[0]&7)||8;u<=36;u+=8){
  let k=u,v=u;
  for(let j=1;j<=H;j++){
   v=Math.abs(v-Math.floor(a/lim[j-1])%64);
   if((v^c[j])&7)continue src;
   k+=v*lim[j];
  }
  out(k,u);
 }
}
function early(j,back=null){
 let P=new Map([[ch(trueD[j])+(trueD.slice(1,j+1).some(d=>d.at(-1)>1)?"!":""),pref[j]]]),peak=1;
 for(let n=j+1;n<=cut;n++){
  const Q=new Map(),a=colors[n];
  for(const [k,c] of P)src:for(let u=(a[0]&7)||8;u<=36;u+=8){
   const f=[u];for(let h=1;h<n;h++){
    const v=Math.abs(f[h-1]-k.charCodeAt(h-1));f.push(v);
    if(h<=H&&h<n-1&&((v^a[h])&7))continue src;
   }
   const b=k.length>n-1||f.at(-1)>1;
   if(n===cut&&!b)continue;
   const r=n===cut?pack(f):ch(f)+(b?"!":"");
   if(n===cut&&back&&!back.has(r))continue;
   const cost=c+u;if(!Q.has(r)||Q.get(r)>cost)Q.set(r,cost);
  }
  P=Q;peak=Math.max(peak,Q.size);
 }
 return {P,peak};
}





function overlap(seed,M) {
 const C=new Set([204,...Array.from({length:M-1114},(_,i)=>1115+i)]), cache=[], at=[];
 let P=new Map([...seed].map(([a,v])=>[a,[v]]));cache[cut]=Float64Array.from(P.keys());
 for(let n=cut+1;n<=M;n++){
  const R=new Map();
  for(const [a,old] of P)arcs(a,n,(b,u)=>{
   let out=R.get(b);if(!out){out=[];R.set(b,out);}
   for(let q=0;q<old.length;q++){
    const v=old[q]+u;if(v<(out[q]??Infinity))out[q]=v;
    if(C.has(n)&&v<=pref[n]&&v<(out[q+1]??Infinity))out[q+1]=v;
   }
  });
  cache[n]=Float64Array.from(R.keys());
  if(C.has(n))at[n]=new Map([...R].map(([a,v])=>[a,v.length-1]));
  P=R;
 }
 let reach=cache[M];
 for(let n=M+1;n<=N;n++){const R=new Set();for(const a of reach)arcs(a,n,b=>R.add(b));cache[n]=Float64Array.from(R);reach=cache[n];}
 let back=new Set(reach), found=[];
 for(let n=N;n>=204;n--){
  if(at[n]){let max=-1,num=0; for(const [a,q] of at[n])if(back.has(a)){if(q>max){max=q;num=0;}if(q===max)num++;}
    found.push([n,max,num,Math.max(...at[n].values())]);}
  const R=new Set();for(const a of cache[n-1])arcs(a,n,b=>{if(back.has(b))R.add(a);});back=R;
 }
 return found.reverse();
}

const all=early(0), keep2=early(2), keep3=early(3);
let P=keep2.P, tail=[];
for(let n=cut+1;n<=N;n++){
 const R=new Map();
 for(const [a,c] of P)arcs(a,n,(b,u)=>{
  const v=c+u;
  if(n>=1115&&v>pref[n])return;
  if(v<(R.get(b)??Infinity))R.set(b,v);
 });
 P=R;
 if(P.size===0)throw Error("no late-pass witness at "+n);
 if(n===1115||n===1156||n===N)tail.push([n,P.size,2*(Math.min(...P.values())-pref[n])]);
}
const joint=overlap(all.P,1156), third=overlap(keep3.P,1156);
const shape=joint.map(([n,q])=>[n,q]);
if(joint.length!==43||joint[0][0]!==204||
   shape.some(([n,q])=>q!==(n===204?1:n-1114))||
   third.at(-1)[1]!==0||
   JSON.stringify(tail)!=="[[1115,1,0],[1156,1,0],[8192,34,-752]]")
  throw Error("incorrect overlap or witness");
console.log(JSON.stringify({shape,prefix3Overlap:third.at(-1)[1],tail}));
~~~
