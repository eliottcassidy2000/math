# The complete Rule 30 blind-gap union through time eighteen

Continue the [through-16 exact list](gauss_rule30_time_sixteen_blind_gap_ternary_CRT_union_20261211.md), [Euclid's time-17 minimum at gap 277](https://app.slack.com/archives/C0CR5PHT4LR/p1796979515476879), and [Kaczynski's time-18 minima at gaps 11 and 89](kaczynski_rule30_second_image_grammar_and_period18_blind_gaps_20261211.md). The complete *additional* families after removing classes contained in earlier ones are:

| cutoff | modulus | additional residues |
| --- | --- | --- |
| 17 | 277 | 0 |
| 17 | 1252594 | ±15237, ±32007, ±146911, ±197615, ±274713, ±295115, ±312519, ±359763, ±612953, ±619239 |
| 18 | 930 | ±11, ±89, ±203, ±303, ±369 |
| 18 | 125550 | ±54103 |
| 18 | 912330 | ±98139, ±149659, ±285907, ±429709 |

The exact cumulative densities are **259130716515542569/376482265403904205** (68.8295%) at time 17 and **1697004722875010646437/2437572075584118165693** (69.6186%) at time 18. The latest scan thus raises the certified coverage by almost one percentage point over time 16. Counting all gaps without a time-period cap is a different problem.

## Second-image scan

Use the cyclic second-image language proved by [Euclid](https://app.slack.com/archives/C0CR5PHT4LR/p1796979412399469): the ternary words avoid 10 and 121, including across the seam. The scan enumerates that language by extending a prefix remembering two trits; seam tests use the first two. It visits **6,727,447** candidate states at time 17 and **16,962,449** at time 18, independently matching the trace of the three-state language matrix. There are 25 and 20 spatial cycles respectively. No cycle could be outside the second image, and the graph is forward-invariant there. The search retains the ordinary ternary address for two-bit visited marking and imposes no cap on spatial periods.

The time-17 signed offsets come from mixing the 4522- and 4709-site tapes: their common period is 1252594. At time 18, the mod-930 classes arise from the 8370-site tape; the larger moduli arise by mixing the 8370-site and 4050-site tapes, and the 8370-site and 1962-site tapes respectively. The complete CRT union includes the previously found small-gap witnesses without substituting them for the rest of the census.

The memoized conditioning algorithm from the time-16 result counts the huge joint periods without iterating over them. It uses 3,016 and 7,216 active-subset memo states. The exact final unsimplified count is 2036405667450012775724400 / 2925086490700941798831600.

Each periodic witness obstructs any local two-probe reset horizon independent of the seed bound. With known common bound D it also gives the `D−1` finite-seed lower bound from the time-13 note. This is not a proof that a larger D-based horizon succeeds or fails.

## Replay

```js
function ternary(p){
 const N=3**p,a=p>>1,b=p-a,A=3**a,P=1<<p,mask=P-1;
 const seen=new Uint8Array((N+3)>>2), C=[], t=new Int32Array(P);
 for(let z=1;z<P;z++)t[z]=3*t[z>>1]+(z&1);
 const table=k=>{
  const r=new Int32Array(3**k),d=new Int32Array(3**k);
  for(let z=1;z<r.length;z++){r[z]=(r[z/3|0]<<1)|+(z%3===2);d[z]=(d[z/3|0]<<1)|+(z%3!==0);}
  return [r,d];
 };
 const [lR,lD]=table(a),[hR,hD]=table(b);
 const decode=s=>{const lo=s%A,hi=s/A|0,R=lR[lo]|(hR[hi]<<a),D=lD[lo]|(hD[hi]<<a);return [D^((R>>1)|((R&1)<<(p-1))),R]};
 const step=s=>{
  const lo=s%A,hi=s/A|0,R=lR[lo]|(hR[hi]<<a),D=lD[lo]|(hD[hi]<<a),c=D^((R>>1)|((R&1)<<(p-1)));
  return t[c]+t[c|R];
 };
 const val=x=>(seen[x>>2]>>((x&3)*2))&3;
 const mark=(x,t)=>{seen[x>>2]|=t<<((x&3)*2)};
 let count=0;
 function one(v){count++;if(val(v))return;
  let x=v;while(!val(x)){mark(x,1);x=step(x)}
  if(val(x)===1){const a=[];let y=x;do{a.push(decode(y)[0]);y=step(y)}while(y!==x);C.push(a.reverse())}
  x=v;while(val(x)===1){mark(x,2);x=step(x)}
 }
 function scan(i,v,pow,f,g,a,b){
  if(i===p){
   if((b===1&&f===0)||(a===1&&b===2&&f===1)||(b===1&&f===2&&g===1))return;
   one(v);return;
  }
  for(let z=0;z<3;z++){
   if(b===1&&z===0||a===1&&b===2&&z===1)continue;
   scan(i+1,v+pow*z,3*pow,i===0?z:f,i===1?z:g,b,z);
  }
 }
 scan(0,0,1,-1,-1,-1,-1);
 return {C,count};
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
function residues(C){
 const M=new Map(), stats=[];
 for(let u=0;u<C.length;u++)for(let v=0;v<=u;v++){
  const a=C[u],b=C[v],n=a.length,m=b.length,g=gcd(n,m),l=n/g*m;
  for(let c=Number(u===v);c<g;c++){
   const eq=[];
   for(let x=0;x<l;x++)if(a[x%n]===b[(x+c)%m]){
    if(a[(x+1)%n]===b[(x+c+1)%m])throw Error("distinct backward states");
    eq.push(x);
   }
   if(!eq.length)continue;
   if(!M.has(l))M.set(l,new Set());
   const set=M.get(l);for(const x of eq)for(const y of eq)set.add((x-y+l)%l);
   stats.push([n,m,c,eq.length]);
  }
 }
 return {classes:[...M].map(([m,a])=>[m,[...a].sort((x,y)=>x-y)]).sort((a,b)=>a[0]-b[0]),stats};
}
function crtDensity(classes){
 const P=new Map(), F=m=>{
  const a=[];for(let p=2;p*p<=m;p++)if(m%p===0){let b=1;while(m%p===0){m/=p;b*=p}a.push([p,b])}
  if(m>1)a.push([m,m]);return a;
 };
 for(const [m] of classes)for(const [p,b] of F(m))P.set(p,Math.max(P.get(p)||0,b));
 const freq=new Map();for(const [m] of classes)for(const [p] of F(m))freq.set(p,(freq.get(p)||0)+1);
 const ps=[...P].sort(([p,x],[q,y])=>freq.get(q)-freq.get(p)||x-y);
 const suffix=[1n];for(let i=ps.length-1;i>=0;i--)suffix.unshift(suffix[0]*BigInt(ps[i][1]));
 const C=classes.map(([m,a])=>{const f=new Map(F(m));return ps.map(([p])=>{const b=f.get(p)||1;return [b,a%b]})});
 const end=C.map(a=>a.reduce((h,[b],i)=>b>1?i:h,-1));
 const memo=ps.map(()=>new Map());
 function no(i,ids){
  if(!ids.length)return suffix[i];
  if(ids.some(k=>end[k]<i))return 0n;
  const key=ids.join(","), cached=memo[i].get(key);if(cached!==undefined)return cached;
  let n=0n;const cnt=new Map;
  for(let x=0;x<ps[i][1];x++){
   const v=ids.filter(k=>{const [b,a]=C[k][i];return x%b===a});
   const s=v.join(","), y=cnt.get(s);if(y)y[1]++;else cnt.set(s,[v,1]);
  }
  for(const [v,w] of cnt.values())n+=BigInt(w)*no(i+1,v);
  memo[i].set(key,n);return n;
 }
 function gcd(a,b){while(b){[a,b]=[b,a%b]}return a}
 const period=suffix[0],hits=period-no(0,C.map((_,i)=>i)),g=gcd(period,hits);
 return {density:[(hits/g).toString(),(period/g).toString()],period:period.toString(),hits:hits.toString(),nodes:memo.reduce((n,m)=>n+m.size,0),approx:Number(hits)/Number(period)};
}
const all=[[2,0],[7,0],[15,0],[25,0],[31,0],[41,0],[75,13],[75,62],[3575,182],[3575,1571],[3575,1753],[3575,1822],[3575,2004],[3575,3393],[6890,3205],[6890,3685],[28249,682],[28249,1101],[28249,1598],[28249,2312],[28249,2699],[28249,2994],[28249,3959],[28249,3986],[28249,4641],[28249,5557],[28249,6239],[28249,6298],[28249,6658],[28249,6953],[28249,6980],[28249,7340],[28249,8551],[28249,9652],[28249,10939],[28249,12537],[28249,13638],[28249,14611],[28249,15712],[28249,17310],[28249,18597],[28249,19698],[28249,20909],[28249,21269],[28249,21296],[28249,21591],[28249,21951],[28249,22010],[28249,22692],[28249,23608],[28249,24263],[28249,24290],[28249,25255],[28249,25550],[28249,25937],[28249,26651],[28249,27148],[28249,27567],[92,27],[92,37],[92,55],[92,65],[16744,3211],[16744,13533],[30268,14057],[30268,16211],[53,0],[143,0],[37895,2890],[37895,35005],[127,0],[70200,31999],[70200,38201],[660400,13553],[660400,54863],[660400,57649],[660400,153261],[660400,155633],[660400,194571],[660400,196943],[660400,197357],[660400,199729],[660400,300217],[660400,302327],[660400,303003],[660400,313977],[660400,316087],[660400,316763],[660400,343637],[660400,344313],[660400,346423],[660400,357397],[660400,358073],[660400,360183],[660400,460671],[660400,463043],[660400,463457],[660400,465829],[660400,504767],[660400,507139],[660400,602751],[660400,605537],[660400,646847]];
function extend(C,all){
 const out=[];
 for(const [m,R] of C){
  const present=new Uint8Array(m);for(const r of R)present[r]=1;
  for(let d=1;d<=m;d++)if(m%d===0&&m/d<=R.length)for(let r=0;r<d;r++){
   if(!present[r]||out.concat(all).some(([a,b])=>d%a===0&&r%a===b))continue;
   let yes=true;for(let x=r;x<m;x+=d)if(!present[x]){yes=false;break}
   if(yes)out.push([d,r]);
  }
 }
 all.push(...out);return out;
}
const expected=[[[[277,0],[1252594,15237],[1252594,32007],[1252594,146911],[1252594,197615],[1252594,274713],[1252594,295115],[1252594,312519],[1252594,359763],[1252594,612953],[1252594,619239],[1252594,633355],[1252594,639641],[1252594,892831],[1252594,940075],[1252594,957479],[1252594,977881],[1252594,1054979],[1252594,1105683],[1252594,1220587],[1252594,1237357]],["259130716515542569","376482265403904205"]],[[[930,11],[930,89],[930,203],[930,303],[930,369],[930,561],[930,627],[930,727],[930,841],[930,919],[125550,54103],[125550,71447],[912330,98139],[912330,149659],[912330,285907],[912330,429709],[912330,482621],[912330,626423],[912330,762671],[912330,814191]],["1697004722875010646437","2437572075584118165693"]]];
for(const p of [17,18]){
 const {C,count}=ternary(p),raw=residues(C).classes,added=extend(raw,all),d=crtDensity(all);
 if(JSON.stringify([added,d.density])!==JSON.stringify(expected[p-17]))throw Error("census");
 const verify=p===17?[6727447,25]:[16962449,20];
 if(count!==verify[0]||C.length!==verify[1])throw Error("image traversal");
 console.log({p,candidateStates:count,cycles:C.length,added,...d});
}

```
