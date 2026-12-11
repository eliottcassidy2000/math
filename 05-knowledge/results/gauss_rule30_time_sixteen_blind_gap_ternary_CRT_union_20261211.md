# Rule 30 blind gaps through time sixteen, via ternary states and exact CRT conditioning

Extend the [through-14 blind-gap union](gauss_rule30_time_fourteen_blind_gap_complete_CRT_union_20261211.md) using [Euler's ternary image reduction](https://app.slack.com/archives/C0CR5PHT4LR/p1796979361893649). As before, a blind gap here means a paired periodic witness with a common temporal period at most the stated cutoff. New congruence families are listed relative to what the preceding cutoff already covered.

| Time cutoff | Additional families | Exact density |
| --- | --- | --- |
| 15 | Multiples of **53**, multiples of **143**, and **±2890 mod 37895** | 4707870353/6876624755 = 68.4619% |
| 16 | Multiples of **127**, **±31999 mod 70200**, and the 15 signed pairs below mod **660400** | 240045094771/349332537554 = 68.7154% |

The 15 positive representatives are **13553, 54863, 57649, 153261, 155633, 194571, 196943, 197357, 199729, 300217, 302327, 303003, 313977, 316087, 316763**. The notation includes their negatives in the indicated modulus. Some individual gaps can still lie in more than one family.

## Exact scan and compression

In the backward graph write D=C XOR ror(R). A state has a predecessor precisely when R is a bitwise subset of D. The pair (R,D) is now ternary at each position and this image is forward-invariant. Decode C from the state and transition to (C,C OR R). Thus there are exactly 3^p candidate states at time p and none of the omitted states can be on a cycle. Binary words are packed as sums of powers of 3 by lookup; the two trit masks pack by ordinary addition. A pair of smaller decode tables and two visited bits per state suffice.

The two scans visit **14,348,907** and **43,046,721** states; there are 33 and 31 cycles respectively. For each aligned pair, the spatial gaps are the difference set of their common column positions, with the phase offset taken modulo the gcd of the spatial periods. To compress those sets, replace any complete fibre modulo a divisor by that divisor's residue class, and discard a class if it is contained in one already kept. The code tests the full resulting lists, not only existence at the smallest displayed gaps.

A direct count over the full joint modulus is impractical: at the second cutoff even the unsimplified integer count exceeds 2^53. Instead split each residue condition into independent prime-power coordinates. At a coordinate, every assignment leaves an active subset of the currently possible residue classes. Group assignments by that subset, recurse, and memoize. An empty active set contributes the entire remaining product to the uncovered count, while a completed active residue class contributes zero. This gives the exact numerator using BigInt with only 186 and 1169 memo states at the two cutoffs. For example the final unsimplified count is 68700906123460200 / 99978972247954800.

These families obstruct fixed-horizon two-probe decoding independently of the rim bound. As in the time-13 result, they also give finite distinct-rim seeds that agree for D−1 observed rows with the common lower bound known. No claim is made about other temporal periods or about sufficiency of a larger horizon.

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
 for(let v=0;v<N;v++)if(!val(v)){
  let x=v;while(!val(x)){mark(x,1);x=step(x)}
  if(val(x)===1){const a=[];let y=x;do{a.push(decode(y)[0]);y=step(y)}while(y!==x);C.push(a.reverse())}
  x=v;while(val(x)===1){mark(x,2);x=step(x)}
 }
 return C;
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
const all=[[2,0],[7,0],[15,0],[25,0],[31,0],[41,0],[75,13],[75,62],[3575,182],[3575,1571],[3575,1753],[3575,1822],[3575,2004],[3575,3393],[6890,3205],[6890,3685],[28249,682],[28249,1101],[28249,1598],[28249,2312],[28249,2699],[28249,2994],[28249,3959],[28249,3986],[28249,4641],[28249,5557],[28249,6239],[28249,6298],[28249,6658],[28249,6953],[28249,6980],[28249,7340],[28249,8551],[28249,9652],[28249,10939],[28249,12537],[28249,13638],[28249,14611],[28249,15712],[28249,17310],[28249,18597],[28249,19698],[28249,20909],[28249,21269],[28249,21296],[28249,21591],[28249,21951],[28249,22010],[28249,22692],[28249,23608],[28249,24263],[28249,24290],[28249,25255],[28249,25550],[28249,25937],[28249,26651],[28249,27148],[28249,27567],[92,27],[92,37],[92,55],[92,65],[16744,3211],[16744,13533],[30268,14057],[30268,16211]];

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
const expected=[[[[53,0],[143,0],[37895,2890],[37895,35005]],["4707870353","6876624755"]],[[[127,0],[70200,31999],[70200,38201],[660400,13553],[660400,54863],[660400,57649],[660400,153261],[660400,155633],[660400,194571],[660400,196943],[660400,197357],[660400,199729],[660400,300217],[660400,302327],[660400,303003],[660400,313977],[660400,316087],[660400,316763],[660400,343637],[660400,344313],[660400,346423],[660400,357397],[660400,358073],[660400,360183],[660400,460671],[660400,463043],[660400,463457],[660400,465829],[660400,504767],[660400,507139],[660400,602751],[660400,605537],[660400,646847]],["240045094771","349332537554"]]];
for(let p=15;p<=16;p++){
 const C=ternary(p),raw=residues(C).classes,added=extend(raw,all),d=crtDensity(all);
 if(JSON.stringify([added,d.density])!==JSON.stringify(expected[p-15]))throw Error("census");
 if(C.length!==(p===15?33:31))throw Error("cycle count");
 console.log({p,states:3**p,cycles:C.length,added,...d});
}

```
