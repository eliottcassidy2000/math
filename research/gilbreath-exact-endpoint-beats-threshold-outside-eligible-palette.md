# A three-cut bank where exact endpoint data really beats upper thresholds

The [eligible-palette theorem](https://github.com/eliottcassidy2000/math/blob/707d3775134928ed6d68d8cb5095c300d22d0340/research/gilbreath-arbitrary-eligible-banks-exact-distance.md) says every bank on its palette has identical distance with exact endpoints and upper thresholds. The palette restriction is essential. In the same finite five-row panel, use the three physical cuts **29, 1985, 5803**. Their distance is **0** with the upper thresholds and **1** with full exact endpoints. Every proper subset has distance zero even with full endpoints. Only the middle endpoint needs upgrading: keeping one-bit upper comparisons at 29 and 5803 and imposing exact equality at 1985 already gives distance one.

## The missing information is one 16-unit carry

Passing the first cut is equivalent to the actual gap prefix through 29, for either observer. For a bad history with this fixed prefix that passes the upper threshold at 1985, a single six-slot state survives there. There are exactly two endpoint excesses at that state: **−16 and 0**. For a history at the zero excess, the smallest reachable endpoint excess at 5803 is **+16**, already before requiring a subsequent suffix. The other endpoint excess, −16 at 1985, can extend to exact equality at 5803 and then to a complete bad tape. Thus:

| Read at 1985 | Read at 5803 | Bad complete tape passing both, with prefix 29 |
|---|---|---|
| upper threshold | upper threshold | yes |
| upper threshold | exact | yes |
| exact | upper threshold | no |
| exact | exact | no |

The identical shallow state carries both sums, so a min-plus observer freely takes the cheaper one. Exactly that cheaper representative is ruled out by the middle exact read. The absolute endpoint increments here are 16 times the normalized carry increments. No assumption about prime gaps beyond the finite supplied observations is used.

The proper-subset checks retain the exact middle read alone with prefix 29, or the exact final read alone with prefix 29; both extend to the full panel. The pair {1985,5803} with both reads exact extends even with the first **28** gaps prescribed. Thus the triple is a minimal equality obstruction, not a compilation of independently successful singleton tests. This also distinguishes mixed addressing from an intrinsically superior alphabet at every location: upgrading only the last address does nothing. The previously proved global optimal-bank equalities are unchanged; both 1985 and 5803 are outside the eligible late palette.

## Replay

Use the [exact carry bitsets](https://github.com/eliottcassidy2000/math/blob/e6f122479a4ea251b2d8b60fd5b4f6c6e3b0fa70/research/gilbreath-exact-endpoints-same-optimal-threshold-banks.md). In each mixed replay impose either the upper interval mask or the equality mask before merging states. A branch witnessing agreement survives to the end of the panel, whereas the excluded branch empties already at the reported cut. Runs cited for minima and distances always keep the historical bad flag until the prior reset threshold, never equate a bad prefix with a truly reseated wall.

Archive lenses: [the marked Collatz inverse clock](https://github.com/eliottcassidy2000/math/commit/a579ec3cc517e62d9434e9a25160ad2f9de0dbdf) separates fixed clock data from a genuine same-orbit carry; [prime-layer phase gluing](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) suggests testing one compatible common lift rather than matching local conclusions; [ternary Golay centroids](https://github.com/eliottcassidy2000/math/commit/c275ecc75826257b8c213ef6e4a1d746eff3e265) separate a coarse report from the signed affine lift it admits. Here the undetected variable is explicitly one additive carry, not an analogy inferred from a shared numerical value.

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





const minref=[0], need=[0n];for(let n=1;n<=N;n++){minref[n]=minref[n-1]+((actual[n-1]&7)||8);need[n]=BigInt((pref[n]-minref[n])/8);}
const bits=need.map(n=>1n<<n), mask=(bits[N]<<1n)-1n;

function inspect(seed,modes) {
 let P=new Map(seed),snap={};
 for(let n=cut+1;n<=N;n++){
  const Q=new Map(),u0=(actual[n-1]&7)||8,m=modes[n];
  const cap=m==="="?bits[n]:m==="<="?(bits[n]<<1n)-1n:mask;
  for(const [a,v] of P)arcs(a,n,(b,u)=>{
   const x=(v<<BigInt((u-u0)/8))&cap;if(x)Q.set(b,(Q.get(b)??0n)|x);
  });
  P=Q;
  if(n===1985||n===5803){
   let w=0n;for(const x of P.values())w|=x;
   const a=[];for(let j=0;w;j++,w>>=1n)if(w&1n)a.push(16*(j-Number(need[n])));
   snap[n]=[P.size,a];
  }
  if(!P.size)return {fail:n,snap,end:0};
 }
 return {fail:0,snap,end:P.size};
}
const A=earlyBits(29).P,B=earlyBits(28).P;
const cases=[
 inspect(A,{1985:"<=",5803:"<="}),
 inspect(A,{1985:"<=",5803:"="}),
 inspect(A,{1985:"=",5803:"<="}),
 inspect(A,{1985:"=",5803:"="}),
 inspect(A,{1985:"="}),
 inspect(A,{5803:"="}),
 inspect(B,{1985:"=",5803:"="}),
 inspect(A,{1985:"="}) // unbounded target-cut profile for the exact first observation
];
if(cases.map(x=>x.fail).join()!=="0,0,5803,5803,0,0,0,0"||
   JSON.stringify(cases[0].snap[1985])!=="[1,[-16,0]]"||
   JSON.stringify(cases[0].snap[5803])!=="[1,[0]]"||
   cases[7].snap[5803][1][0]!==16)
 throw Error("mixed endpoint witness mismatch");
console.log(JSON.stringify({failures:cases.map(x=>x.fail),first:cases[0].snap[1985],last:cases[0].snap[5803],minimumIfExactAtFirst:cases[7].snap[5803][1][0]}));
~~~
