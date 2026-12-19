# The 82 mixed five-block Pareto placements all fail the marks through 10³⁶

For every marked-admissible mixed five-block placement through start spread 8·10¹² in the [82-placement guard census](https://github.com/eliottcassidy2000/math/blob/dd5c58612c6732bd73ca0c73dc00cbbf83e037e6/research/erdos-gilbreath-mixed-five-fence-pareto-census.md), no start through **10³⁶** can put primes at all the marks. No restriction is imposed on the factors of the holes, so this also eliminates these placements as actual consecutive-prime windows in that range.

The least prime prefix that excludes all 82 is **113**. At 109 there is only one surviving integer start, shared by four variants:
```
s = 619791147961480673816016660044065777
relative starts = (0,3478181929350,4057777205610,4351590515400,5261140146390)
types = (c,a,a,a,a), (c,a,a,b,a), (c,b,a,a,a), (c,b,a,b,a)
```
It dies at 113 in every variant because the marked offset 3478181929590, local offset 240 in block two, is preserved by both variants of that block. This is one integer surviving four tests, not four different integers. The matched offset is **not** the isolated local hole 130 from the [nearest quintuple's guard obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/b771bb6684165f8d4bdab765e9cffa85760df072/abstract-concepts/shared-hole-fences-local-star-vs-global-core.md).

Grouping by the 38 distinct vectors of relative starts yields a stronger switch-blind test: keep only the marked offsets common to *every* admissible orientation and tape assignment at that vector (at least 233 marks). Those 38 smaller mark sets still all fail through 113 up to the same height. This is the multiblock analog of the [common 46-mark single-board screen](https://github.com/eliottcassidy2000/math/blob/fc47b20aa6781ad9299ccbd9c5df1dc04642db00/research/littlewood-gilbreath-frontier-common-46-mark-exclusion-through-10e24.md).

## Certificate and scope

The replay rebuilds the 82 placements from the cited census and runs the [previous mark-only CRT sieve](https://github.com/eliottcassidy2000/math/blob/51f4128ecb39e627d40bc50f022b7735d800bcaf/research/weil-gilbreath-mixed-four-five-mark-only-10e36.md) at both prime cutoffs. At 109 the CRT prefilter leaves 1298 phase groups and 3,658,771 placement/start candidates to screen. At 113 the chosen prefilter changes and leaves 1322 groups and 3,651,258 placement/start candidates. In each run: impose every singleton prime residue, split by the tightest remaining ratios until the intervals are small, then exhaustively sieve indices within every resulting class. Any start at most 2000 is checked separately on the first block. All singleton representatives used here exceed 2000.

Three independent archive ingredients enter: rebuilding the admissible placements from the local-to-global wheel, separating the hole certificate from the marked-prime screen, and retaining orientation labels until identical integer survivors can be actually identified. None of this decides a larger spread, higher starts, or the uniform prime-gap and difference-run estimates needed for Gilbreath.

```js
const X=[[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,82,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,8,18,24,30,38,44,50,60,68,72,78,84,92,102,108,110,114,122,128,134,138,140,144,152,162,170,180,182,192,194,198,204,212,222,224,234,242,248,254,260,270,278,282,284,290,294],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,214,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,210,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,4,10,12,16,24,34,40,46,52,60,70,72,82,90,96,100,102,112,114,124,132,142,150,154,156,160,166,172,180,184,186,192,202,210,216,222,226,234,244,250,256,264,270,276,286,294]];
const result=(()=>{
const CAP=8000000000000;
const P=Array.from({length:234},(_,i)=>i+2).filter(p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;});
const H=P.map(p=>X.map(O=>Array.from({length:p},(_,h)=>O.reduce((m,x)=>m|1n<<BigInt((x+h)%p),0n))));
const F=P.map(p=>(1n<<BigInt(p))-1n), M=223092870,cap=CAP;
const ok=(i,j,s,k=-1,t=0)=>!P.some((p,a)=>p<=(k<0?94:141)&&(H[a][i][0]|H[a][j][s%p]|(k<0?0n:H[a][k][t%p]))===F[a]);
function res(i,j){
 let a=[0],m=1;
 for(let z=0;P[z]<=23;z++){
  const p=P[z],tmp=[];
  for(const old of a)for(let n=0;n<p;n++){const k=old+n*m;
   if((H[z][i][0]|H[z][j][k%p])!==F[z])tmp.push(k);}
  a=tmp;m*=p;
 }
 return a;
}
const adj=[];
for(let i=0;i<6;i++)for(let j=0;j<6;j++){
 const arr=[];
 for(const a of res(i,j))for(let h=a||M;h<=cap;h+=M)if(ok(i,j,h)){
  const v=X[i].at(-1);
  if(h<=v&&String(X[i].filter(x=>x>=h))!==String(X[j].map(x=>x+h).filter(x=>x<=v)))continue;
  arr.push(h);
 }
 adj.push(arr);
}
const L=X.map((_,i)=>X.flatMap((_,j)=>adj[6*i+j].map(h=>({j,h}))).sort((a,b)=>a.h-b.h));
const E=adj.map(a=>new Set(a)); const pair=(u,v)=>E[6*u.j+v.j].has(v.h-u.h);
const bad=(i,z)=>P.filter((p,r)=>{if(p>47*(z.length+1))return false;let q=H[r][i][0];for(const u of z)q|=H[r][u.j][u.h%p];return q===F[r];});

const good=[]; const count=[0,0,0], ex=[null,null,null], lo=[Infinity,Infinity,Infinity];
for(let i=0;i<6;i++)for(let k=0;k<L[i].length;k++){
 const d=L[i][k];
 const Z=L[i].slice(0,k).filter(a=>a.h<d.h&&pair(a,d)&&ok(i,a.j,a.h,d.j,d.h));
 for(let b=1;b<Z.length;b++)for(let a=0;a<b;a++){
  const u=Z[a], v=Z[b]; if(u.h>=v.h||!pair(u,v)||!ok(i,u.j,u.h,v.j,v.h)||!ok(u.j,v.j,v.h-u.h,d.j,d.h-u.h))continue;
  for(let c=b+1;c<Z.length;c++){
   const w=Z[c], Y=[u,v,w,d], sites=[{h:0,j:i},...Y];
   const n=sites.filter(x=>x.j%3===2).length;
   if(!n||n===5||w.h<=v.h||!pair(u,w)||!pair(v,w))continue;
   if(!ok(i,u.j,u.h,w.j,w.h)||!ok(i,v.j,v.h,w.j,w.h)||!ok(u.j,v.j,v.h-u.h,w.j,w.h-u.h)||!ok(u.j,w.j,w.h-u.h,d.j,d.h-u.h)||!ok(v.j,w.j,w.h-v.h,d.j,d.h-v.h))continue;
   let allFour=true;
   for(let r=0;r<5;r++){const g=sites.filter((_,j)=>j!==r),f=g.shift();if(bad(f.j,g.map(x=>({j:x.j,h:x.h-f.h}))).length){allFour=false;break}}
   let B=allFour?bad(i,Y):[], slot=!allFour?0:B.length?1:2;
   count[slot]++;if(slot===2)good.push([sites.map(x=>x.j),sites.map(x=>x.h)]);if(d.h<lo[slot]){lo[slot]=d.h;ex[slot]=[];}if(d.h===lo[slot])ex[slot].push([sites.map(x=>x.j),sites.map(x=>x.h),B]);
  }
 }
}
return {count,lo,ex,good,pairs:L.reduce((s,x)=>s+x.length,0)};
})();

function scan(rows,cap){

const input=rows;
const primes=Array.from({length:cap-1},(_,i)=>i+2).filter(p=>{for(let i=2;i*i<=p;i++)if(p%i===0)return false;return true;});
const B=10n**36n, tally=[];
for(const [w,h,marks] of input) {
 const A=marks??w.flatMap((j,i)=>X[j].map(x=>h[i]+x));
 const pairs=primes.map(p=>{const no=new Set(A.map(x=>(p-x%p)%p));const yes=Array.from({length:p},(_,a)=>a).filter(a=>!no.has(a));return {p,P:BigInt(p),yes,no:[...no]}});
 const prime0=x=>x>=2&&primes.every(p=>p*p>x||x%p!==0);
 for(let s=2;s<=2000;s++)if(X[w[0]].every(z=>prime0(s+z)))throw Error("small");
 let start=0n,M=1n;
 for(const {P,yes} of pairs.filter(x=>x.yes.length===1)){while(start%P!==BigInt(yes[0]))start+=M;M*=P;}
 if(start<=2000n)throw Error("tiny CRT root");
 const available=pairs.filter(x=>x.yes.length>1).sort((a,b)=>a.yes.length*b.p-b.yes.length*a.p||a.p-b.p);
 const basis=[]; let step=M;
 for(let i=0;B/step>100000n;i++){const e=available[i];basis.push(e);step*=e.P;}
 const chosen=new Set(basis.map(x=>x.p));
 const rest=pairs.filter(x=>x.yes.length!==1&&!chosen.has(x.p));
 let total=0n, phases=0, max=0, ws=[], checkpoint=0, nonzero=[];
 function sieve(s){
  const N=1+Number((B-s)/step), used=new Uint8Array(N);let left=N;
  total+=BigInt(N);phases++;
  for(const {p,P,no} of rest){
   const a=Number(s%P),m=Number(step%P);let inv=1;while((m*inv)%p!==1)inv++;
   for(const t of no){const u=(t+p-a)*inv%p;
    for(let j=u;j<N;j+=p)if(!used[j]){
     used[j]=1;if(!--left){
      if(p>=max){if(p>max){max=p;ws=[];}const k=s+BigInt(j)*step;const b=A.filter(z=>(k+BigInt(z))%P===0n);ws.push([k.toString(),b]);}
      return;
     }
    }
   }
   if(p===109)checkpoint+=left;
  }
  for(let j=0;j<N;j++)if(!used[j])nonzero.push(String(s+BigInt(j)*step));
 }
 function dfs(i,s,m){
  if(s>B)return;
  if(i===basis.length){sieve(s);return;}
  const {p,P,yes}=basis[i],a=Number(s%P),b=Number(m%P);let inv=1;while((b*inv)%p!==1)inv++;
  for(const z of yes)dfs(i+1,s+m*BigInt((z+p-a)*inv%p),m*P);
 }
 dfs(0,start,M);
 tally.push({w,h,basis:basis.map(x=>x.p),M:String(M),start:String(start),step:String(step),phases,total:String(total),checkpoint,max,ws,nonzero});
}
return tally;
}

if(result.good.length!==82)throw Error("input census");
const expected=[[109,1298,3658771],[113,1322,3651258]];
for(const [cap,phases,total] of expected){
 const out=scan(result.good,cap);
 if(out.reduce((m,z)=>m+z.phases,0)!==phases||out.reduce((m,z)=>m+Number(z.total),0)!==total)throw Error("screen census");
 const s=out.filter(z=>z.nonzero.length).map(z=>[z.w,z.nonzero]);
 const want=cap===113?[]:[[[5,3,3,3,3],["619791147961480673816016660044065777"]],[[5,3,3,4,3],["619791147961480673816016660044065777"]],[[5,4,3,3,3],["619791147961480673816016660044065777"]],[[5,4,3,4,3],["619791147961480673816016660044065777"]]];
 if(JSON.stringify(s)!==JSON.stringify(want))throw Error("survivors");
}
if((BigInt("619791147961480673816016660044065777")+3478181929590n)%113n!==0n)throw Error("prime witness");

const groups=new Map();
for(const [w,h] of result.good){const k=h.join(), group=groups.get(k)||[];group.push(w);groups.set(k,group);}
const common=[...groups].map(([k,W])=>{
 const h=k.split(",").map(Number), ms=W.map(w=>new Set(w.flatMap((j,i)=>X[j].map(x=>h[i]+x))));
 return [W[0],h,[...ms[0]].filter(v=>ms.every(s=>s.has(v)))];
});
if(common.length!==38||Math.min(...common.map(x=>x[2].length))!==233||scan(common,113).some(x=>x.nonzero.length))throw Error("common marks");

```
