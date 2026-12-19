# Three companion cuts protect the noisy Gilbreath endpoint pivot

Fix any true gap prefix of length 29–44 in the finite five-row cap-36 panel. Use the exact read at 1985 (as a potentially corrupted report), at least one window cut in [5803,5871], and one additional distinct address after the prescribed prefix. Among **individually inconclusive** addresses, exactly three choices for that additional address give separation distance 2, enough to survive one flagged erasure anywhere:

    2124, 2125, 2762.

This works for every choice of the window cut and whether the companion and window reads are full endpoints or upper thresholds. It answers the limitation in [Euler's noisy-pivot result](https://github.com/eliottcassidy2000/math/blob/f2cd294f9fdfd4cecc439863d40ab3b7187693b1/research/gilbreath-carry-window-distance-and-noisy-pivot.md): more reports of the same late carry cannot protect the pivot, but a genuinely incompatible earlier fiber can.

## The exact compatibility graph and noise budget

Use any nonempty set of w window cuts, any subset T of the three companion cuts, and the exact pivot. Let b=|T| and q=|T∩{2124,2125}|. The exact distance is

    1+b+w − max(w, q, 1).

In the agreement graph on those selected reads, all window addresses are realized together by the cheaper carry, and the pair 2124/2125 is realized by a different bad tape. No companion can agree with a window read or with the exact pivot. Cut 2762 cannot agree jointly with either other companion. The pivot and each singleton companion separately have complete bad witnesses. These witnesses are exact, so either allowed observer at the companions or in the window gives the same Hamming distance. Taking all three companions and any two or more window reads attains **distance 4**, enough for any one wrong plus one erased report, or three erasures. Without the pivot, the same three companions and at least two window reads attain distance 3.

## Why only these three backups work

With the true prefix through 29 fixed, the full-suffix min-plus profiles conditioned on agreement at a candidate address give:
- 2124 jointly admits 2125 and then no later upper read until 6061.
- 2125 admits no later upper read until 6061.
- 2762 admits no later upper read at all.

The constraints are stronger if the prescribed prefix extends to 44, and the exact singleton and pair witnesses were verified with 44 fixed. The pivot cannot agree jointly with any of these candidates because they are all before 5803, the first later upper read compatible even with the cheaper carry.

For completeness, the [middle-pivot census](https://github.com/eliottcassidy2000/math/blob/74a8ec77288be633dcfe2f570503c8278637f462/research/gilbreath-unique-endpoint-pivot-and-arbitrary-suffix-banks.md) exhausts the early individually inconclusive candidates. Those through 44 are matched by the cheap-branch witness itself. Each other individually inconclusive candidate between 44 and 2793 (apart from the pivot) has a bad complete tape with true prefix 44 matching that candidate and **every exact endpoint from 5803 on**. From 2793 onward a single full bad tape already agrees with every exact endpoint. Thus no other individually inconclusive singleton backup can protect against erasure of the pivot. An individually decisive read is deliberately excluded from this classification.

Archive lenses: [smoothing certificates and Bott–Adams comparison](https://github.com/eliottcassidy2000/math/commit/6084f3b0f7c77b1e89286fcffa84c32f995aa89d) distinguish an independent witness from repeated reports of a retained mark; [fault-tolerant tournament support](https://github.com/eliottcassidy2000/math/commit/9654fd82e2cd7ccfd5dd7f7b355672e414e33a9e) suggests charging ambiguity to physical observations, not to the number of copies of one logical bit; [marked integral clock realizations](https://github.com/eliottcassidy2000/math/commit/8ee13e71f68aed5d2cf78c50dd4e42897061bfed) separate a visible period from its supporting integral comparison. Here the extra fault tolerance is certified by incompatibility of complete tapes, not by multiple votes on the same carry.

## Node replay

The standalone replay combines a conditional suffix min-plus scan and the existing exact carry-bitset scan. Exact singleton checks use unrestricted suffix reachability after the last named address, not a bound on an unobserved final endpoint.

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
function earlyBits(j,back=null){
 let P=new Map([[ch(trueD[j])+(trueD.slice(1,j+1).some(d=>d.at(-1)>1)?"!":""),1n]]),peak=1;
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
   const base=(a[0]&7)||8; const cost=c<<BigInt((u-base)/8);Q.set(r,(Q.get(r)??0n)|cost);
  }
  P=Q;peak=Math.max(peak,Q.size);
 }
 return {P,peak};
}





function marks(seed) {
 let P=new Map(seed), snap=[];
 function cache(n){snap[n]=[Float64Array.from(P.keys()),Int32Array.from(P.values())];}
 cache(cut);
 for(let n=cut+1;n<=N;n++){const Q=new Map();for(const [a,c] of P)arcs(a,n,(b,u)=>{const v=c+u;if(v<(Q.get(b)??Infinity))Q.set(b,v);});P=Q;cache(n);}
 const m=[];let back=new Set(P.keys());
 for(let n=N;n>=cut;n--){const [A,V]=snap[n];let best=Infinity;for(let i=0;i<A.length;i++)if(back.has(A[i]))best=Math.min(best,V[i]);m[n]=2*(best-pref[n]);if(n===cut)break;const Q=new Set();for(const a of snap[n-1][0])arcs(a,n,b=>{if(back.has(b))Q.add(a);});back=Q;}
 return m;
}
function intervals(I){const o=[];for(const x of I){const p=o.at(-1);if(p&&x===p[1]+1)p[1]=x;else o.push([x,x]);}return o;}

const minref=[0], need=[0n];for(let n=1;n<=N;n++){minref[n]=minref[n-1]+((actual[n-1]&7)||8);need[n]=BigInt((pref[n]-minref[n])/8);}
const bits=need.map(n=>1n<<n), mask=(bits[N]<<1n)-1n;
function exact(seed,goals=()=>false,stop=N) {
 let P=new Map([...seed].map(([a,v])=>[a,BigInt(v)])), all=[], join=[], ways=[];
 ways[cut]=P.size;
 for(let n=cut+1;n<=stop;n++){
  const Q=new Map(), u0=(actual[n-1]&7)||8;
  for(const [a,v] of P)arcs(a,n,(b,u)=>{
   let t=(v<<BigInt((u-u0)/8))&(goals(n)?bits[n]:mask);
   if(t)Q.set(b,(Q.get(b)??0n)|t);
  });
  P=Q;ways[n]=P.size;
  if((P.get(pack(colors[n]))??0n)&bits[n])join.push(n);
  if(!P.size)return {fail:n,all,join,ways};
 }
 return {fail:0,all,join,ways};
}
function eqSupported(seed,gates=new Set()){
 // Suffix routing must include high-cost states even if the exact-prefix scan truncates those states.
 let rr=new Map([...seed].map(([a,v])=>[a,BigInt(v)])), catchAt=[], reach=[];
 reach[cut]=Float64Array.from(rr.keys());
 for(let n=cut+1;n<=N;n++){
  const Q=new Map(), u0=(actual[n-1]&7)||8;
  for(const [a,v] of rr)arcs(a,n,(b,u)=>Q.set(b,(Q.get(b)??0n)|((v<<BigInt((u-u0)/8))&(gates.has(n)?bits[n]:mask))));
  rr=Q; reach[n]=Float64Array.from(rr.keys());
  catchAt[n]=Float64Array.from([...rr].filter(([a,v])=>v&bits[n]).map(x=>x[0]));
 }
 let back=new Set(rr.keys()),yes=[],sz={};
 for(let n=N;n>cut;n--){
   const k=catchAt[n].filter(a=>back.has(a)).length;if(k){yes.push(n);sz[n]=k;}
   const P=new Set();for(const a of reach[n-1])arcs(a,n,b=>{if(back.has(b))P.add(a);});back=P;
 }
 return {yes:yes.reverse(),sz};
}

function census(seed){
 let rs=new Set(seed.keys()), forward=[],back=[];forward[cut]=Float64Array.from(rs);
 for(let n=cut+1;n<=N;n++){const Q=new Set();for(const a of rs)arcs(a,n,b=>Q.add(b));rs=Q;forward[n]=Float64Array.from(rs);}
 back[N]=rs;
 for(let n=N;n>cut;n--){const Q=new Set();for(const a of forward[n-1])arcs(a,n,b=>{if(back[n].has(b))Q.add(a);});back[n-1]=Q;}
 let P=new Map(seed), out=[],solo=[],splice=0;
 for(let n=cut+1;n<=N;n++){
  const Q=new Map(),u0=(actual[n-1]&7)||8;
  for(const [a,v] of P)arcs(a,n,(b,u)=>{if(!back[n].has(b))return;const z=(v<<BigInt((u-u0)/8))&mask;if(z)Q.set(b,(Q.get(b)??0n)|z);});P=Q;
  if((P.get(pack(colors[n]))??0n)&bits[n]){splice=n;break;}
  const lo=new Map(),eq=new Map(), bound=(bits[n]<<1n)-1n;let carriers=[];
  for(const [a,v] of P){const x=v&bound;if(x){let k=(x&(-x)).toString(2).length-1;lo.set(a,minref[n]+8*k);carriers.push([a,2*(minref[n]+8*k-pref[n]),!!(v&bits[n])]);}if(v&bits[n])eq.set(a,pref[n]);}
  if(lo.size&&!eq.size)solo.push(n);if(!lo.size||!eq.size)continue;
  const idx=[],marg=[],yes=[];
  function stepcost(X,t){const R=new Map();for(const [a,v] of X)arcs(a,t,(b,u)=>{if(back[t].has(b)&&v+u<(R.get(b)??Infinity))R.set(b,v+u);});return R;}
  let U=lo,V=eq;
  for(let t=n+1;t<=N;t++){
   U=stepcost(U,t);V=stepcost(V,t);const a=2*(Math.min(...U.values())-pref[t]),b=2*(Math.min(...V.values())-pref[t]);
   if(a<=0)yes.push(t);if(a<=0&&b>0){idx.push(t);marg.push([a,b]);}
  }
  out.push([n,carriers.length,carriers.map(p=>p.slice(1)),intervals(idx),[...new Set(marg.map(x=>x.join(",")))],intervals(yes)]);
 }
 return {splice,out,solo};
}

const A=earlyBits(29).P,F=earlyBits(44).P;
const p=census(A), W=[5803,5871], guards=[2124,2125,2762];
const specials=p.out.filter(row=>row[0]!==1985&&!row[5].some(([a,b])=>a<=W[1]&&b>=W[0])).map(row=>row[0]);
if(p.splice!==2793||specials.join()!==guards.join())throw Error("wrong backup set");
for(const row of p.out){
 const m=row[0];if(m===1985||guards.includes(m))continue;
 if(exact(F,n=>n===m||n>=5803).fail)throw Error("no common exact suffix "+m);
}
const E=eqSupported(F),Q=eqSupported(F,new Set([2124]));
if(guards.some(m=>!E.yes.includes(m))||!Q.yes.includes(2125))throw Error("backup witnesses missing");
const a=p.out.find(x=>x[0]===2124),b=p.out.find(x=>x[0]===2125),t=p.out.find(x=>x[0]===2762);
if(JSON.stringify(a[5])!=="[[2125,2125],[6061,8192]]"||JSON.stringify(b[5])!=="[[6061,8192]]"||t[5].length)throw Error("wrong compatibility graph");
console.log(JSON.stringify({specials,backupPair:[2124,2125],tail:W}));
~~~
