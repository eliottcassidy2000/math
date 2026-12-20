# Quartic geodesics need budget 460, and every sharp middle has degree nine

[The quartic syndrome theorem](https://github.com/eliottcassidy2000/math/blob/3def9827f0d08136cbc002038545e55084493608/research/hadamard-radial-quartic-repair-exact-syndrome.md) sets the best Boolean-degree-four final repair at 510 edits over F32. At that exact total cost, the following staged optima hold:

| First translation direction | Endpoint decision | Least first-stage cap | Palettes attaining cap | Ordered palette–endpoint pairs |
|---|---|---:|---:|---:|
| Fixed direction 2 | chosen for it | 460 | 12 | 12 |
| Adversarially revealed | endpoint may adapt | 470 | 12 | — |
| Adversarially revealed | one endpoint fixed beforehand | 470 | 6 | 6 |

At fixed direction and cap 460 each of the 12 sharp routes has **Boolean degree nine in the middle**, even though its endpoint has degree four. In contrast, [the sharp quintic endpoint stage](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ee2ea719fa049c0bd6ddb9adeab78594b4a21646/research/euler-project11-degree-five-geodesic-middle-degree.md) can have middle degree seven. Neither statement imposes or solves a middle-degree bound at a looser edit cap.

## The cost and syndrome filters commute with the free ties

Use Gauss's [endpoint-dependent first-stage charge](https://github.com/eliottcassidy2000/absolute-shtuka/blob/602d06b0e19d0508044f389214483d56d3ebaac5/research/gauss-project11-degree-five-geodesic-repair.md). With a final label a in the corrected four-point square, every bad first-matching pair must be sent directly to a for a geodesic; good pairs may wait. Thus the minimal first charge is f+J_e(a), where f counts bad pairs and J_e(a) counts those with neither endpoint labeled a. At that minimal charge the middle is forced. This expression applies to a nonmajority endpoint too, which matters at degree four.

For Hadamard's free majority directions, **each** J_e(a) is constant on every free coset, not merely on the majority list. In the all-distinct case it is one for every a; in 2+2, both majority labels have the same charge, and both absent labels have the same charge. All other patterns have no free direction. Therefore the syndrome quotient preserves three simultaneous stage charges, as well as edit distance. This is the marked-observation point: it is safe to eliminate a tie only after checking every score one intends to read.

By the quartic census only palettes of unrestricted distance 500 can reach 510. The extra two units of five edits can come from one local move of cost two or two moves of cost one on distinct Frobenius orbits. Enumerate these sparse patterns in the quotient by the pinned quartic code plus all free directions. Keep precisely those whose syndrome equals the majority baseline syndrome. Every surviving pattern lifts; its number of distinct lifts is 2^(dim C + dim F − dim(C+F)), with C the quartic code and F the free space. Different patterns are disjoint endpoint classes because each local option represents a different coset of the free directions. This recovers all 90 eligible palettes and their possible charge vectors; optimizing the maximum before or after the endpoint choice gives the displayed different palette counts.

## Exact witness and middle check

A palette that works for the fixed cap and also the nonadaptive worst-direction cap is `201333`. Its 52-bit-pair correction tape in quotient orbit order (including the pin) is

    0300002012123013000012130202201001330221201132203022

and its three first charges are (470,460,460). For the fixed-direction minimum, build the unique sharp middle on the nine-bit quotient by direction 2: retain a good pair's label and put the endpoint label on a bad pair. Subtract the trace baseline throughout. The Boolean subset Möbius transform of each of the 12 middle tables has a nonzero degree-nine coefficient, while the endpoint's highest nonzero term has degree four. This verifies the threshold on all sharp fixed-direction routes, not just one witness.

## Replay

```js
function board(g,mod){
 const q=1<<g,mul=(a,b)=>{let c=0;for(;b;b>>=1){if(b&1)c^=a;a<<=1;if(a&q)a^=mod;}return c};
 const pow=(a,n)=>{let b=1;for(;n;n>>=1,a=mul(a,a))if(n&1)b=mul(a,b);return b};
 const mark=new Int32Array(q).fill(-1),R=[];mark[0]=-2;mark[1]=-4;
 for(let s=2;s<q;s++)if(mark[s]===-1){let a=s;do{mark[a]=R.length;a=mul(a,a)}while(a!==s);R.push(s);}
 const inverse=Array.from({length:q},(_,a)=>a?pow(a,q-2):0);
 const sq=new Map(),terms=[];
 for(let x=0;x<q;x+=2)for(let y=0;y<q;y+=2){
   const v=[];let m=0,c=0;
   for(let i=0;i<4;i++){const a=x^(i&1),b=y^(i>>1),j=a?mark[mul(b,inverse[a])]:b?-3:-1;v.push(j);if(j<0)c^=-j-1;else m^=1<<j;}
   const k=m*4+c;sq.set(k,(sq.get(k)||0)+1);terms.push(v);
 }
 return {R,sq,terms,mark,mul,inverse};
}
function quart(){
 const BB=board(5,37), q=32,L=31,{mark,mul,inverse,R}=BB;
 const rot=i=>((mul((i>>4)*2,(i>>4)*2)>>1)*16)+(mul((i&15)*2,(i&15)*2)>>1);
 const tr=x=>{let a=0;for(let i=0;i<5;i++,x=mul(x,x))a^=x;return a;};
 const rep=[],orb=[],see=new Set();
 for(let i=0;i<256;i++)if(!see.has(i)){const s=[];let j=i;do{see.add(j);s.push(j);j=rot(j)}while(j!==i);rep.push(i);orb.push(s);}
 const pc=i=>{let z=0;while(i){z++;i&=i-1}return z;};
 const basis=new Map,add=(B,z,c=0n)=>{while(z){const d=z&-z;if(B.has(d)){let [e,f]=B.get(d);z^=e;c^=f;}else{B.set(d,[z,c]);return true}}return false;};
 const quotient=(B,z)=>{let w=0n,c=0n;while(z){const d=z&-z;if(B.has(d)){let [e,f]=B.get(d);z^=e;c^=f;}else{w^=d;z^=d;}}return [w,c];};
 const at=(i,a)=>BigInt(a)<<BigInt(2*(i-1));
 for(let i=1;i<256;i++)if(pc(i)<=4){
   let z=0n;for(let j=1;j<orb.length;j++)if(orb[j].reduce((m,k)=>m^+((k&i)===i),0))z|=at(j,1);
   add(basis,z);add(basis,z<<1n);
 }
 if(basis.size!==68||rep.length!==52)throw Error("code");
 const summaries={fixed:[1e6,0,0],adapt:[1e6,0,0],nonadapt:[1e6,0,0]}, totals={};
 let bestEx=null; const hists={},fix=[];
 const minupd=(k,c,f,query)=>{if(c>summaries[k][0])return;if(c<summaries[k][0])summaries[k]=[c,0,0];summaries[k][1]++;summaries[k][2]+=f;if(k==="nonadapt")bestEx=query;};
 for(let n=0;n<4096;n++){
  let P=Array.from({length:6},(_,i)=>n>>2*i&3),N=Array(4).fill(0);for(const a of P)N[a]++;if(N.some(a=>!(a&1)))continue;
  const B=new Map(basis), rec=[],f=[0,0,0];let baseline=0,base=0n,nd=0;
  for(let i=1;i<rep.length;i++){
   const x=(rep[i]>>4)*2,y=(rep[i]&15)*2,h=tr(x)^2*tr(y),v=[];
   for(let j=0;j<4;j++){const a=x^(j&1),b=y^(j>>1),t=a?mark[mul(b,inverse[a])]:b?-3:-1;v.push((t<0?-t-1:P[t])^j^h);}
   const muls=Array(4).fill(0);for(const j of v)muls[j]++;
   const M=Math.max(...muls), ref=muls.indexOf(M),T=[];
   for(let a=0;a<4;a++)if(muls[a]===M)T.push(a^ref);
   for(const d of T)if(d){if(add(B,at(i,d),at(i,d))){}}
   nd+=Math.log2(T.length);baseline+=5*(4-M);base^=at(i,ref);
   for(let e=1;e<4;e++)for(let j=0;j<4;j++)if(j<(j^e)&&v[j]!==v[j^e])f[e-1]++;
   rec.push({i,M,ref,T,v,muls});
  }
  if(baseline!==500)continue;
  const opt=[],s0=quotient(B,base)[0],Lifts=2**(68+nd-B.size);
  let J0=[0,0,0];
  for(const t of rec){
   const Js=a=>[1,2,3].map(e=>t.v.reduce((s,x,j)=>s+ +(j<(j^e)&&x!==t.v[j^e]&&x!==a&&t.v[j^e]!==a),0));
   const S=Js(t.ref);J0=J0.map((x,j)=>x+S[j]);let done=new Set();
   for(let a=0;a<4;a++)if(t.M-t.muls[a]>0&&t.M-t.muls[a]<=2&&!done.has(a)){
    for(let b of t.T)done.add(a^b);
    const z=at(t.i,a^t.ref),temp=Js(a);
    opt.push({i:t.i,a,w:t.M-t.muls[a],J:temp.map((x,j)=>x-S[j]),z,s:quotient(B,z)[0]});
   }
  }
  let out=[];
  const addOpt=O=>{const mt=O.reduce((b,o)=>b^o.z,base),r=quotient(B,mt);if(r[0]!==0n)throw Error("bad lift");out.push({V:f.map((a,j)=>5*(a+J0[j]+O.reduce((z,o)=>z+o.J[j],0))),code:mt^r[1]});};
  for(const o of opt)if(o.w===2&&o.s===s0)addOpt([o]);
  const one=opt.filter(o=>o.w===1),table=new Map();
  for(const o of one){for(const p of table.get(o.s^s0)||[])if(o.i!==p.i)addOpt([o,p]);if(!table.has(o.s))table.set(o.s,[]);table.get(o.s).push(o);}
  if(!out.length)continue;
  let histMin=[Math.min(...out.map(o=>o.V[1])),Math.max(...f.map((_,e)=>Math.min(...out.map(o=>o.V[e])))),Math.min(...out.map(o=>Math.max(...o.V)))];
  let best=out.find(o=>Math.max(...o.V)===histMin[2]);
  const tape=(x)=>Array.from({length:52},(_,i)=>i?Number(x>>BigInt(2*(i-1))&3n):0).join("");
  ["fixed","adapt","nonadapt"].forEach((k,i)=>{const c=histMin[i];
   const count=i===0?out.filter(o=>o.V[1]===c).length:i===2?out.filter(o=>Math.max(...o.V)===c).length:0;
   minupd(k,c,count*Lifts,{P,V:best.V,code:tape(best.code)});
  });
  if(histMin[0]===460) for(const o of out)if(o.V[1]===460)fix.push({P,V:o.V,code:tape(o.code),Lifts});
  const t=histMin.join(",");hists[t]=(hists[t]||0)+1;
 }
 return {summaries,bestEx,hists,fix};
}
function midDeg(z){
 const b=board(5,37),{mark,mul,inverse}=b;
 const rot=i=>((mul((i>>4)*2,(i>>4)*2)>>1)*16)+(mul((i&15)*2,(i&15)*2)>>1);
 const tr=x=>{let a=0;for(let i=0;i<5;i++,x=mul(x,x))a^=x;return a;};
 const ix=Array(256).fill(-1);let id=0;for(let i=0;i<256;i++)if(ix[i]<0){let x=i;do{ix[x]=id;x=rot(x)}while(x!==i);id++;}
 const P=(x,y)=>{const j=x?mark[mul(y,inverse[x])]:y?-3:-1;return j<0?-j-1:z.P[j];};
 const F=new Uint8Array(512);let f=0,D=0;
 for(let x=0;x<32;x++)for(let y=0;y<32;y+=2){
 const base=tr(x)^2*tr(y),a=P(x,y)^base,b=P(x,y^1)^base^2,
 c=Number(z.code[ix[16*(x>>1)+(y>>1)]]);
 F[16*x+(y>>1)]=a===b?a:c;
 f+=(a!==F[16*x+(y>>1)])+(b!==F[16*x+(y>>1)]);
 D+=(a!==c)+(b!==c);
 }
 const deg=(pp,N)=>{const A=[...pp];for(let s=1;s<N;s*=2)for(let i=0;i<N;i++)if(i&s)A[i]^=A[i^s];let k=0;for(let i=1;i<N;i++)if(A[i]){let v=i,d=0;while(v){d++;v&=v-1}k=Math.max(k,d);}return k};
 let end=Array.from({length:256},(_,i)=>Number(z.code[ix[i]]));return {f,D,mid:deg(F,512),end:deg(end,256)};
}
const r=quart(),hist={};
for(const x of r.fix){const a=midDeg(x);if(a.f!==460||a.D!==510||a.end!==4||x.Lifts!==1)throw Error("witness"); hist[a.mid]=(hist[a.mid]||0)+1;}
if(JSON.stringify(r.summaries)!=='{"fixed":[460,12,12],"adapt":[470,12,0],"nonadapt":[470,6,6]}' ||
 JSON.stringify(hist)!=='{"9":12}' || Object.values(r.hists).reduce((a,b)=>a+b,0)!==90)throw Error("census");
```

Scope: fixed finite F32 palettes and Hamming-geodesic repair. No claim about a reduced field-polynomial cap, a degree-30 retraction, or integral descent.
