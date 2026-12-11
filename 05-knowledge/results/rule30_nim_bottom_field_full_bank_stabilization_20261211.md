# The entire bottom-field Rule 30 bank property stabilizes at width sixteen

The [universal deletion frontier](https://github.com/eliottcassidy2000/math/commit/b7c74fd3194e502e0b6a4eaf36575d8b90f10575) asks for the smallest installed banks. Here the classification is for **every subset** of the fifteen nonzero weights in the bottom Nim field F16. A bank is good at width sixteen **if and only if it is good at every dyadic width from sixteen onward**. In fact every width-sixteen good bank is good at widths four and eight as well. The entire monotone family, and not just the minimum installed-row frontier, has stabilized.

There are **795 inclusion-minimal universal banks**: 165 on seven weights, 615 on eight, and 15 on nine. An arbitrary bottom-field bank is universally good if and only if it contains one of these. The local three-block check is therefore a complete yes/no test for this restricted carrier, even though local radical conditions on a single mask were only necessary. In comparison, width eight has 225,345,15 inclusion-minimal banks in sizes seven, eight, nine; precisely 60 of those seven-row optima do not lift to sixteen. This does not constrain weights from larger Nim fields or higher passes of the CA.

## Why the classifications agree at larger widths

For a bank of nonzero weights, independence of its old and once-updated Nim scalars is exactly the nonexistence of a nonzero joint Walsh mask surviving every row. Use the [masked-cycle criterion](./hadamard_rule30_nim_width16_exact_independence_20261211.md): an odd path contributes its alternating radical parity, and a full even cycle contributes both alternating parities. This criterion is necessary and sufficient for the single-row factor to be nonzero.

A failed width-sixteen bank fails at every larger dyadic width by repeating a surviving **pair of masks** through the longer cyclic word. The four-bit subfield action commutes with repetition. If the local transformed edge mask has any missing edge, the longer masked cycle has replicated copies of the same path components; the radical tests are exactly repeated. If all edges are present, the alternating parities on the longer cycle are the XOR of the repeated alternating parities from length sixteen and still vanish. The repeated global pair remains nonzero. The same carry-free repetition argument gives nested good families at widths four, eight and sixteen.

For the positive direction, run the exact width-sixteen classification and restrict it to banks contained in {1,…,15}; the distinguished weight 16 belongs to a larger field and is not permitted. Because exact goodness is upward closed under adding independent weighted rows, it suffices to certify the inclusion-minimal banks. For each, apply the [three-block core test](./kaczynski_rule30_nim_seven_row_bank_all_widths_20261211.md). It uses local odd-path radical tests on overlapping four-bit blocks, and repeatedly deletes pair states with no entering or leaving edge. All **795** candidates have just the zero pair left, so no periodic nonzero mask can survive at any covered dyadic width. Periodically unwrapping one or two blocks makes the test valid there too.

The exhaustive replay below combines the exact finite-width lower test with the independent local upper certificate. First it enumerates witness downsets at width sixteen by rollback elimination, as in [Cauchy’s finite-width deletion catalogue](./cauchy_rule30_nim_width16_complete_row_erasure_frontier_20261211.md). Then it calls the core test only on the inclusion-minimal positive cases. An exact local proof for each extends to all supersets by monotonicity. Thus this also classifies the entire physical erasure profile of *any* fixed bank, not merely the optimum at each erasure budget. It concerns fixed row deletion independently of input data, not adversarial value-dependent selection.

## Combined replay

```js
const result=(function(){
const n=16,N=1<<n,full=N-1;
function nm(a,b,d){
 if(d===1)return a&b;
 const h=d>>1,M=(1<<h)-1, a0=a&M,a1=a>>h,b0=b&M,b1=b>>h;
 const c=nm(a1,b1,h),lo=nm(a0,b0,h)^nm(c,1<<(h-1),h);
 return lo|((nm(a0^a1,b0^b1,h)^nm(a0,b0,h))<<h);
}
const mul=[],tr=[];
for(let w=0;w<n;w++){
 const cols=Array.from({length:n},(_,j)=>nm(w+1,1<<j,n));
 const dual=cols.map((_,i)=>cols.reduce((z,x,j)=>z|((x>>i&1)<<j),0));
 const T=new Uint16Array(N),U=new Uint16Array(N);
 for(let b=1;b<N;b++){const h=b&-b,j=31-Math.clz32(h);T[b]=T[b^h]^cols[j];U[b]=U[b^h]^dual[j]}
 mul.push(T);tr.push(U);
}
const pc=new Uint8Array(N);for(let i=1;i<N;i++)pc[i]=pc[i>>1]+(i&1);
const rad=Array(N);
for(let b=0;b<N;b++){
 let L=b^((b<<1|b>>15)&full)^(b>>1|(b&1)<<15),q=[];
 if(b===full)q=[0x5555,0xaaaa];
 else {
  let cut=0;while(b>>cut&1)cut++;
  let i=(cut+1)&15,len=0,z=0;
  for(let j=0;j<n;j++,i=(i+1)&15){
   if(!(len&1))z|=1<<i;len++;
   if(!(b>>i&1)){if(len&1)q.push(z);z=0;len=0}
  }
 }
 rad[b]=q.map(z=>z|((pc[L&z]&1)<<n));
}
let coverage=new Uint8Array(N),remaining6=8008;
function mark(c){
 if(pc[c]<6||coverage[c])return;
 coverage[c]=1;if(pc[c]===6)remaining6--;
 for(let u=c;u;u&=u-1)mark(c^(u&-u));
}
const eq=[],piv=new Int32Array(n),changed=new Int16Array(n);
for(let b=1;b<N;b++){
 for(let w=0;w<n;w++)eq[w]=rad[tr[w][b]].map(z=>mul[w][z&full]|(z&N));
 let used=0;
 function dfs(w,s){
  const all=s|(full^((1<<w)-1));
  if(pc[all]<6||coverage[all])return;
  if(w===n){mark(s);return}
  let q=used,ok=true;
  for(let x of eq[w]){
   while(x&full){const j=31-Math.clz32(x&full);if(piv[j])x^=piv[j];else{piv[j]=x;changed[used++]=j;break}}
   if(x===N){ok=false;break}
  }
  if(ok)dfs(w+1,s|1<<w);
  while(used>q)piv[changed[--used]]=0;
  dfs(w+1,s);
 }
 dfs(0,0);
}
const totals=Array(n+1).fill(0),mins=Array(n+1).fill(0),freq=Array(n).fill(0);
let minChoice=null,robust=[];
for(let s=1;s<N;s++)if(pc[s]>=6&&!coverage[s]){
 totals[pc[s]]++;
 let first=true,all=true;
 for(let z=s;z;z&=z-1){const t=s^(z&-z);if(pc[t]>=6&&!coverage[t])first=false;else all=false;}
 if(first)mins[pc[s]]++;
 if(pc[s]===7){for(let k=0;k<n;k++)freq[k]+=s>>k&1;}
 if(pc[s]>=8&&all)robust.push(s);
}
const show=x=>Array.from({length:n},(_,i)=>i+1).filter(i=>x>>(i-1)&1);
if(remaining6!==0||totals[7]!==221)throw Error(JSON.stringify({remaining6,totals}));
const dist=new Uint8Array(N),frontier=Array.from({length:10},()=>null), hist=Array.from({length:17},()=>Array(11).fill(0)), examples=Array.from({length:10},()=>null);
for(let s=1;s<N;s++){
 if(pc[s]<7||coverage[s]){hist[pc[s]][0]++;continue;}
 let d=17;
 for(let z=s;z;z&=z-1)d=Math.min(d,dist[s^(z&-z)]+1);
 dist[s]=d;hist[pc[s]][d]++;
 for(let e=0;e<d;e++)if(frontier[e]===null||pc[s]<frontier[e]){frontier[e]=pc[s];examples[e]=show(s);}
}
if(frontier.slice(0,5).join()!=="7,10,12,15,"||hist[10][2]!==262||hist[12][3]!==5||hist[15][4]!==2||hist[16][4]!==1)throw Error("erasure frontier");

const universal=function(W){const F=[[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]];
function mul(a,b){
  const x=a&3,y=a>>2,z=b&3,w=b>>2;
  const lo=F[x][z], hi=F[y][w], mix=F[x^y][z^w];
  return (lo^F[2][hi])|((mix^lo)<<2);
}
function parity(x){let p=0;for(;x;x&=x-1)p^=1;return p;}
const T=W.map(w=>Array.from({length:16},(_,v)=>
  [0,1,2,3].reduce((a,k)=>a|(parity(mul(w,1<<k)&v)<<k),0)));
const S=[];
for(let s=0;s<256;s++) if(T.every(t=>{
  const b=t[s>>4],a=t[s&15];
  return ((b&3)||!((a>>1^b>>2)&1))&&((b&6)||!((a>>2^b>>3)&1));
})) S.push(s);
function pair(s,t){
  return T.every(M=>{
    const b=M[s>>4],a=M[s&15], B=M[t>>4],A=M[t&15];
    const bad3=!(b&12)&&((a>>3^B)&1);
    const bad0=!(b&8)&&!(B&1)&&((A^B>>1)&1);
    return !bad3&&!bad0;
  });
}
function triple(s,t,u){
  return T.every(M=>{
    const b=M[s>>4]|(M[t>>4]<<4)|(M[u>>4]<<8);
    const a=M[s&15]|(M[t&15]<<4)|(M[u&15]<<8);
    const ell=a^b^(b<<1)^(b>>1);
    for(let start=0,end=0;end<12;end++)
      if(end===11||!(b>>end&1)){
        if(start>0&&end<11&&((end-start)&1)===0){
          let z=0;for(let i=start;i<=end;i+=2)z|=1<<i;
          if(parity(ell&z))return false;
        }
        start=end+1;
      }
    return true;
  });
}
const keys=S.flatMap(s=>S.filter(t=>pair(s,t)).map(t=>(s<<8)|t));
const adj=new Map(keys.map(k=>[k,S.filter(u=>pair(k&255,u)&&
               triple(k>>8,k&255,u)).map(u=>((k&255)<<8)|u)]));
let active=keys, stages=[keys.length];
while(true){
  const universe=new Set(active);
  const incoming=new Set(active.flatMap(k=>adj.get(k)).filter(k=>universe.has(k)));
  const keep=active.filter(k=>incoming.has(k)&&adj.get(k).some(j=>universe.has(j)));
  if(keep.length===active.length)break;
  stages.push(keep.length);active=keep;
}
const arcs=[...adj.values()].reduce((s,x)=>s+x.length,0);
return {good:active.length===1&&active[0]===0,stages};};

const mhist={},fails=[];
for(let s=1;s<32768;s++)if(dist[s]){
 let minimal=true;for(let z=s;z;z&=z-1)if(dist[s^(z&-z)]){minimal=false;break;}
 if(minimal){const h=mhist[pc[s]]??=[0,0];const r=universal(show(s));h[+r.good]++;
 if(!r.good)fails.push({s,W:show(s),st:r.stages});}
}
return {hist:mhist,fail:fails.length,example:fails.slice(0,10)};
})();
if(JSON.stringify(result.hist)!==JSON.stringify({7:[0,165],8:[0,615],9:[0,15]}) || result.fail)
 throw Error("stabilization replay");
console.log(result);
```

## Addendum: the width-four end of the tower

The direct Walsh theorem also gives the exact deletion frontier on independent four-bit rows, where the local good family is strictly larger. The entire width-four monotone family has 150,345,45 inclusion-minimal banks on 6,7,8 weights. With 0,1,2,3 fixed deletions, the minimum physical row counts are **6,9,13,15**, with 150,35,45,1 optimal banks respectively. Four deletions fail even if all fifteen weights are installed. This is a rectangular multirow model and need not fit a four-by-four square.

The standalone check below makes the distinction explicit. For each nonconstant joint Walsh mode mark the set of weights retaining it and all its subbanks; then compute deletion distance by shortest paths up this monotone family. It uses the exact width-four Nim basis, no extrapolation from width eight. For example the nine weights {1,2,3,4,6,7,9,11,14} handle any one deletion at width four, though no nine weights handle one deletion at width eight. The two smallest erasure thresholds strictly increase as widths grow; the thresholds at two and three deletions do not.

```js
const a=(function(){
function nim(a,b,n=4){if(n===1)return a&b;let h=n>>1,m=(1<<h)-1,A=a&m,B=a>>h,C=b&m,D=b>>h;
let bd=nim(B,D,h);return (nim(A,C,h)^nim(1<<(h-1),bd,h))|((nim(A,D,h)^nim(B,C,h)^bd)<<h);}
const N4=16,N=N4, by=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>nim(i,j)));
const parity=x=>{x^=x>>4;x^=x>>2;x^=x>>1;return x&1;};
const R=x=>(((x<<1)|(x>>3))&15)^(x|((x>>1)|((x&1)<<3)));
const bad=Array.from({length:N},(_,b)=>{let v=Int16Array.from({length:N},(_,x)=>parity(b&R(x))?-1:1);
 for(let j=1;j<N;j*=2)for(let i=0;i<N;i+=2*j)for(let k=i;k<i+j;k++){let x=v[k],y=v[k+j];v[k]=x+y;v[k+j]=x-y;}
 return v;});
const pairs=[];for(let b=1;b<N;b++)for(let a=0;a<N;a++)pairs.push([a,b]);
const trans=by.map(v=>Array.from({length:N},(_,x)=>{let t=0;for(let k=0;k<4;k++)t|=parity(x&v[1<<k])<<k;return t;}));


const badSets=new Uint8Array(32768);
function mark(s){if(badSets[s])return;badSets[s]=1;for(let q=s;q;q&=q-1)mark(s^(q&-q));}
for(const [a,b] of pairs){let s=0;for(let w=1;w<=15;w++)if(bad[trans[w][b]][trans[w][a]])s|=1<<(w-1);mark(s);}
const H={},all={};for(let s=1;s<32768;s++)if(!badSets[s]){const z=s.toString(2).replaceAll("0","").length;all[z]=(all[z]??0)+1;
let min=true;for(let q=s;q;q&=q-1)if(!badSets[s^(q&-q)]){min=false;break;}if(min)H[z]=(H[z]??0)+1;}
const d=new Uint8Array(32768), frontier=[];
for(let s=1;s<32768;s++)if(!badSets[s]){
 let r=16;for(let q=s;q;q&=q-1)r=Math.min(r,1+d[s^(q&-q)]);d[s]=r;
 const k=s.toString(2).replaceAll("0","").length,W=Array.from({length:15},(_,i)=>i+1).filter(i=>s>>(i-1)&1);
 for(let e=0;e<r;e++){const t=frontier[e];if(!t||t.k>k)frontier[e]={k,count:1,W};else if(t.k===k)t.count++;}
}
return {H,all,frontier};
})();
if(JSON.stringify(a.H)!==JSON.stringify({6:150,7:345,8:45}) ||
 a.frontier.map(t=>t.k).join()!=="6,9,13,15" ||
 a.frontier.map(t=>t.count).join()!=="150,35,45,1")throw Error("width four");
console.log(a);
```
