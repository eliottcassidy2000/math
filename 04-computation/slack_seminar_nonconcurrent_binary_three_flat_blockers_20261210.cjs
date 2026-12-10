/* Exact nonconcurrent three-flat exclusion on 8x8x8. See the matching research note. No dependencies. */

function chainFull(){

const lin=(a,b,c)=>Array.from({length:8},(_,x)=>((x&1)?a:0)^((x&2)?b:0)^((x&4)?c:0));
const G=[];for(let a=1;a<8;a++)for(let b=1;b<8;b++)if(b!==a)for(let c=1;c<8;c++)if(c!==a&&c!==b&&c!==(a^b))G.push(lin(a,b,c));
const ind=new Map(G.map((A,i)=>[A.join(""),i]));
const cs=G.map(C=>{let D=[];C.forEach((x,i)=>D[x]=i);return G.map(A=>ind.get(D.map(x=>C[A[x]]).join("")))});
const dot=(x,y)=>((x&y)^((x&y)>>1)^((x&y)>>2))&1;
const dual=G.map(g=>Array.from({length:8},(_,u)=>dot(u,g[1])+2*dot(u,g[2])+4*dot(u,g[4])));
const image=new Uint8Array(512);
for(let u=1;u<8;u++)for(let v=1;v<8;v++)for(let w=1;w<8;w++)for(let x=0;x<8;x++)image[64*u+8*v+w]|=1<<(4*dot(u,x)+2*dot(v,x)+dot(w,x));
let bad=[];
for(let u=1;u<8;u++)for(let v=1;v<8;v++)for(let w=1;w<8;w++)if(image[64*u+8*v+w]!==255)bad.push([u,v,w,image[64*u+8*v+w]]);
function gen(a,b){const S=[];for(let i=0;i<8;i++)S.push(64*i+8*G[a][i]+G[b][i]);return S;}
const seen=new Uint8Array(168*168), first=gen(0,0);
const m=(a,b)=>ind.get(G[b].map(k=>G[a][k]).join(""));
const order=a=>{let h=a,t=1;while(h){h=m(a,h);t++;}return t;};
const od=G.map((_,i)=>order(i));
function field(a,b,c,d){
 const Q=[a,b,c,d].filter(Boolean);if(!Q.length||od[Q[0]]!==7)return false;
 return Q.every(x=>m(Q[0],x)===m(x,Q[0]));
}

const flip=Array.from({length:8},(_,p)=>Uint8Array.from({length:256},(_,m)=>{
 let n=0;for(let k=0;k<8;k++)if(m>>k&1)n|=1<<(k^p);return n;
}));
let situations=0,total=0,extra,counts=[];
for(let a=0;a<168;a++)for(let b=0;b<168;b++){
 if(seen[a*168+b])continue;for(const C of cs)seen[C[a]*168+C[b]]=1;
 if(G[a].some((x,i)=>i&&x===i&&G[b][i]===i)) continue;
 const bad2=[];
 for(const [u,v,w,f] of bad){
   const need=255^(f|image[64*u+8*dual[a][v]+dual[b][w]]);
   if(need)bad2.push([u,v,w,need]);
 }
 for(let t=1;t<8;t++){
  situations++;
  const needs=bad2.map(([u,v,w,n])=>[u,v,w,flip[4*dot(u,t)+2*dot(v,G[a][t])+dot(w,G[b][t])][n]]);
  needs.sort((p,q)=>q[3].toString(2).replaceAll("0","").length-p[3].toString(2).replaceAll("0","").length);
  for(let c=0;c<168;c++)for(let d=0;d<168;d++){
   let ok=true;
   for(const [u,v,w,n] of needs) if((n&image[64*u+8*dual[c][v]+dual[d][w]])!==n){ok=false;break;}
   if(!ok)continue;
   const off=64*t+8*G[a][t]+G[b][t];
   const S=gen(c,d).map(x=>x^off),T=[...new Set(first.concat(gen(a,b),S))];
   if(T.length!==22)continue;
   const inter=S.filter(x=>first.includes(x)),I=S.filter(x=>gen(a,b).includes(x));
   if(inter.length)continue;
   total++;
   if(!extra)extra={a,b,c,d,t,inter:inter.length,I:I.length,T};
  }
 }
}
return {situations,total,extra};

}

function chainDefective(){

const lin=(a,b,c)=>Array.from({length:8},(_,x)=>((x&1)?a:0)^((x&2)?b:0)^((x&4)?c:0));
const dot=(x,y)=>((x&y)^((x&y)>>1)^((x&y)>>2))&1;
const maps=[],fields=new Map(),full=[];
for(let a=0;a<8;a++)for(let b=0;b<8;b++)for(let c=0;c<8;c++){
 const f=lin(a,b,c),mask=f.reduce((s,x)=>s|(1<<x),0),d=mask.toString(2).replaceAll("0","").length;
 if(d!==4&&d!==8)continue;
 const rec={f,d,mask,dual:Array.from({length:8},(_,u)=>dot(u,a)+2*dot(u,b)+4*dot(u,c))};
 maps.push(rec);
 if(d===8)full.push(rec);
 else if(!(mask&2)){
   if(!fields.has(mask))fields.set(mask,[]);
   fields.get(mask).push(rec);
 }
}
const H=[...fields.keys()],flat=H.flatMap(h=>fields.get(h)),canonical=H.map(h=>{const pts=[1,2,3,4,5,6,7].filter(x=>h>>>x&1);return fields.get(h).find(({f})=>f[1]===pts[0]&&f[2]===pts[1]&&!f[4]);});
const id=full[0],fixT=full.filter(A=>A.f[1]===1),pack=(x,y,z)=>64*x+8*y+z;
const B=id.f.map(x=>pack(x,x,x)),p=73;
function pts(A,C,D){return A.f.map((x,i)=>pack(x,C.f[i],D.f[i]));}
function common(A,C,D){return A.f.some((x,i)=>i&&x===C.f[i]&&x===D.f[i]);}
const key=S=>S.slice().sort((a,b)=>a-b).join(",");
function orbit(S){
 const keys=[];
 for(const {f} of fixT)keys.push(key(S.map(x=>pack(f[x>>6],f[x>>3&7],f[x&7]))));
 return keys;
}
const img=new Uint8Array(512),flip=Array.from({length:8},(_,p)=>Uint8Array.from({length:256},(_,m)=>{
 let n=0;for(let k=0;k<8;k++)if(m>>k&1)n|=1<<(k^p);return n;
}));
for(let u=0;u<8;u++)for(let v=0;v<8;v++)for(let w=0;w<8;w++)for(let x=0;x<8;x++)img[pack(u,v,w)]|=1<<(4*dot(u,x)+2*dot(v,x)+dot(w,x));
const tests=[];
for(let u=1;u<8;u++)for(let v=1;v<8;v++)for(let w=1;w<8;w++)
 if(img[pack(u,v,w)]!==255)tests.push([u,v,w,img[pack(u,v,w)],4*dot(u,1)+2*dot(v,1)+dot(w,1)]);
const pop=x=>x.toString(2).replaceAll("0","").length;
function run(m){
 const seen=new Set();let classes=0,raw=0,num=0,solutions=[];
 for(const D0 of (m<3?[id]:canonical))
 for(const D1 of (m===1?full:flat))
 for(const D2 of flat){
  if(common(D0,D1,D2))continue; 
  const P=pts(D0,D1,D2),k=key(P);
  if(seen.has(k))continue;for(const K of orbit(P))seen.add(K);
  classes++;
  const S=[];
  for(const [u,v,w,diag,sh] of tests){
    const need=255^(diag|img[pack(D0.dual[u],D1.dual[v],D2.dual[w])]);
    if(need)S.push([u,v,w,flip[sh][need],pop(need)]);
  }
  S.sort((x,y)=>y[4]-x[4]);
  for(const C0 of (m<3?[id]:[D0]))
  for(const C1 of (m===1?full:fields.get(D1.mask)))
  for(const C2 of fields.get(D2.mask)){
    raw++;let ok=true;
    for(const [u,v,w,n] of S)if((n&img[pack(C0.dual[u],C1.dual[v],C2.dual[w])])!==n){ok=false;break;}
    if(!ok||common(C0,C1,C2))continue;
    num++;if(solutions.length<2)solutions.push({P,C:pts(C0,C1,C2).map(x=>x^p)});
  }
 }
 return {m,classes,raw,num,solutions};
}
return [run(1),run(2),run(3)];

}

function oneLineFull(){

const lin=(a,b,c)=>Array.from({length:8},(_,x)=>((x&1)?a:0)^((x&2)?b:0)^((x&4)?c:0));
const G=[];for(let a=1;a<8;a++)for(let b=1;b<8;b++)if(b!==a)for(let c=1;c<8;c++)if(c!==a&&c!==b&&c!==(a^b))G.push(lin(a,b,c));
const ind=new Map(G.map((A,i)=>[A.join(""),i]));
const cs=G.map(C=>{let D=[];C.forEach((x,i)=>D[x]=i);return G.map(A=>ind.get(D.map(x=>C[A[x]]).join("")))});
const dot=(x,y)=>((x&y)^((x&y)>>1)^((x&y)>>2))&1;
const dual=G.map(g=>Array.from({length:8},(_,u)=>dot(u,g[1])+2*dot(u,g[2])+4*dot(u,g[4])));
const image=new Uint8Array(512);
for(let u=1;u<8;u++)for(let v=1;v<8;v++)for(let w=1;w<8;w++)for(let x=0;x<8;x++)image[64*u+8*v+w]|=1<<(4*dot(u,x)+2*dot(v,x)+dot(w,x));
let bad=[];
for(let u=1;u<8;u++)for(let v=1;v<8;v++)for(let w=1;w<8;w++)if(image[64*u+8*v+w]!==255)bad.push([u,v,w,image[64*u+8*v+w]]);
function gen(a,b){const S=[];for(let i=0;i<8;i++)S.push(64*i+8*G[a][i]+G[b][i]);return S;}
const seen=new Uint8Array(168*168), first=gen(0,0);
const m=(a,b)=>ind.get(G[b].map(k=>G[a][k]).join(""));
const order=a=>{let h=a,t=1;while(h){h=m(a,h);t++;}return t;};
const od=G.map((_,i)=>order(i));
function field(a,b,c,d){
 const Q=[a,b,c,d].filter(Boolean);if(!Q.length||od[Q[0]]!==7)return false;
 return Q.every(x=>m(Q[0],x)===m(x,Q[0]));
}

const diff=new Uint8Array(256), shift=new Uint8Array(256), rankp=new Uint8Array(512);
for(let m=1;m<256;m++){
 const lo=31-Math.clz32(m&-m);shift[m]=lo;
 for(let i=0;i<8;i++)if(m>>i&1)diff[m]|=1<<(i^lo);
}
const dots=Array.from({length:512},(_,a)=>Uint8Array.from({length:512},(_,b)=>{
 let x=a&b;x^=x>>>8;x^=x>>>4;x^=x>>>2;x^=x>>>1;return x&1;
}));
const normal=Array.from({length:512},(_,x)=>[0,x&7,x&56,x&63,x&448,x&455,x&504,x]);
let modes=0,tries=0,found=[];
function put(b,key,rhs){let x=key|(rhs<<9);
 for(let h=8;h>=0;h--)if(x>>h&1){
  if(b[h])x^=b[h];else{b[h]=x;return true;}
 }
 return x===0;
}
const LA=Array.from({length:256},(_,mask)=>[1,2,3,4,5,6,7].filter(z=>!(Array.from({length:8},(_,i)=>i).some(x=>(mask>>x&1)&&dot(z,x)))));
const B=gen(0,0);
for(let a=0;a<168;a++)for(let b=0;b<168;b++){
 if(seen[168*a+b])continue;for(const C of cs)seen[168*C[a]+C[b]]=1;
 const A=gen(a,b), intersection=A.filter(x=>B.includes(x));if(intersection.length!==2)continue;
 modes++;
 const req=[];
 for(const [u,v,w,f] of bad){
   const need=255^(f|image[64*u+8*dual[a][v]+dual[b][w]]);
   if(need)req.push([u,v,w,diff[need],shift[need],need.toString(2).replaceAll("0","").length]);
 }
 req.sort((a,b)=>b[5]-a[5]);
 const S=[...new Set(A.flatMap(x=>B.map(y=>x^y)))];
 const bs=new Uint16Array(9);
 for(let c=0;c<168;c++)for(let d=0;d<168;d++){
   tries++;let pos=true;
   for(const [u,v,w,D] of req)if((D&image[64*u+8*dual[c][v]+dual[d][w]])!==D){pos=false;break;}
   if(!pos)continue;
   const C=gen(c,d);
   if(C.some(x=>x&&S.includes(x)))continue;
   const ell=dots.findIndex((row,j)=>j&&S.every(x=>!row[x])&&C.every(x=>!row[x]));
   bs.fill(0);if(!put(bs,ell,1))throw Error("ell");
   for(const [u,v,w,D,s] of req){
     const I=image[64*u+8*dual[c][v]+dual[d][w]];
     const q=64*u+8*v+w;
     for(const z of LA[I])if(!put(bs,normal[q][z],dot(z,s))){pos=false;break;}
     if(!pos)break;
   }
   if(!pos)continue;
   let p=0;for(let h=0;h<9;h++)if(bs[h]&&((bs[h]>>>9)^dots[bs[h]&511][p]))p|=1<<h;
   found.push({a,b,c,d,p,T:[...new Set(A.concat(B,C.map(x=>x^p)))]});
 }
}
return {modes,tries,found};

}

function oneLineDefective(){

const lin=(a,b,c)=>Array.from({length:8},(_,x)=>((x&1)?a:0)^((x&2)?b:0)^((x&4)?c:0));
const dot=(x,y)=>((x&y)^((x&y)>>1)^((x&y)>>2))&1;
const maps=[],fields=new Map(),full=[];
for(let a=0;a<8;a++)for(let b=0;b<8;b++)for(let c=0;c<8;c++){
 const f=lin(a,b,c),mask=f.reduce((s,x)=>s|(1<<x),0),d=mask.toString(2).replaceAll("0","").length;
 if(d!==4&&d!==8)continue;
 const rec={f,d,mask,dual:Array.from({length:8},(_,u)=>dot(u,a)+2*dot(u,b)+4*dot(u,c))};
 maps.push(rec);
 if(d===8)full.push(rec);
 else if(mask&2){
   if(!fields.has(mask))fields.set(mask,[]);
   fields.get(mask).push(rec);
 }
}
const H=[...fields.keys()],flat=H.flatMap(h=>fields.get(h)),canonical=H.map(h=>{const pts=[1,2,3,4,5,6,7].filter(x=>h>>>x&1);return fields.get(h).find(({f})=>f[1]===pts[0]&&f[2]===pts[1]&&!f[4]);});
const id=full[0],fixT=full.filter(A=>A.f[1]===1),pack=(x,y,z)=>64*x+8*y+z;
const B=id.f.map(x=>pack(x,x,x)),p=73;
function pts(A,C,D){return A.f.map((x,i)=>pack(x,C.f[i],D.f[i]));}
function common(A,C,D){return A.f.some((x,i)=>i&&x===C.f[i]&&x===D.f[i]);}
const key=S=>S.slice().sort((a,b)=>a-b).join(",");
function orbit(S){
 const keys=[];
 for(const {f} of fixT)keys.push(key(S.map(x=>pack(f[x>>6],f[x>>3&7],f[x&7]))));
 return keys;
}
const img=new Uint8Array(512),flip=Array.from({length:8},(_,p)=>Uint8Array.from({length:256},(_,m)=>{
 let n=0;for(let k=0;k<8;k++)if(m>>k&1)n|=1<<(k^p);return n;
}));
for(let u=0;u<8;u++)for(let v=0;v<8;v++)for(let w=0;w<8;w++)for(let x=0;x<8;x++)img[pack(u,v,w)]|=1<<(4*dot(u,x)+2*dot(v,x)+dot(w,x));
const tests=[];
for(let u=1;u<8;u++)for(let v=1;v<8;v++)for(let w=1;w<8;w++)
 if(img[pack(u,v,w)]!==255)tests.push([u,v,w,img[pack(u,v,w)],4*dot(u,1)+2*dot(v,1)+dot(w,1)]);
const pop=x=>x.toString(2).replaceAll("0","").length;

const diff=new Uint8Array(256), shift=new Uint8Array(256);
for(let m=1;m<256;m++){
 const lo=31-Math.clz32(m&-m);shift[m]=lo;
 for(let i=0;i<8;i++)if(m>>i&1)diff[m]|=1<<(i^lo);
}
const dots=Array.from({length:512},(_,a)=>Uint8Array.from({length:512},(_,b)=>{
 let x=a&b;x^=x>>>8;x^=x>>>4;x^=x>>>2;x^=x>>>1;return x&1;
}));
const normal=Array.from({length:512},(_,x)=>[0,x&7,x&56,x&63,x&448,x&455,x&504,x]);
function put(b,key,rhs){let x=key|(rhs<<9);
 for(let h=8;h>=0;h--)if(x>>h&1){
  if(b[h])x^=b[h];else{b[h]=x;return true;}
 }
 return x===0;
}
const LA=Array.from({length:256},(_,mask)=>[1,2,3,4,5,6,7].filter(z=>!(Array.from({length:8},(_,i)=>i).some(x=>(mask>>x&1)&&dot(z,x)))));
function run(m){
 const seen=new Set();let classes=0,raw=0,num=0,solutions=[];
 const bs=new Uint16Array(9);
 for(const D0 of (m<3?[id]:canonical))
 for(const D1 of (m===1?full:flat))
 for(const D2 of flat){
  const P=pts(D0,D1,D2);
  if(P.filter(x=>B.includes(x)).length!==2)continue; 
  const k=key(P);if(seen.has(k))continue;for(const K of orbit(P))seen.add(K);
  classes++;
  const S=[], U=[...new Set(P.flatMap(x=>B.map(y=>x^y)))];
  if(U.length!==32)throw Error("rank of pair");
  for(const [u,v,w,diag] of tests){
    const need=255^(diag|img[pack(D0.dual[u],D1.dual[v],D2.dual[w])]);
    if(need)S.push([u,v,w,diff[need],shift[need],pop(need)]);
  }
  S.sort((x,y)=>y[5]-x[5]);
  const restrictions=[];
  [D0,D1,D2].forEach((D,j)=>{if(D.d===4)restrictions.push(LA[D.mask][0]<<(6-3*j));});
  for(const C0 of (m<3?[id]:[D0]))
  for(const C1 of (m===1?full:fields.get(D1.mask)))
  for(const C2 of fields.get(D2.mask)){
    raw++;let ok=true;
    for(const [u,v,w,d] of S)if((d&img[pack(C0.dual[u],C1.dual[v],C2.dual[w])])!==d){ok=false;break;}
    if(!ok)continue;
    const C=pts(C0,C1,C2);
    if(C.some(x=>x&&U.includes(x)))continue;
    const ell=dots.findIndex((row,j)=>j&&U.every(x=>!row[x])&&C.every(x=>!row[x]));
    if(ell<0)throw Error("ell");
    bs.fill(0);put(bs,ell,1);
    for(const z of restrictions)if(!put(bs,z,1)){ok=false;break;}
    if(!ok)continue;
    for(const [u,v,w,d,s] of S){
      const I=img[pack(C0.dual[u],C1.dual[v],C2.dual[w])],q=pack(u,v,w);
      for(const z of LA[I])if(!put(bs,normal[q][z],dot(z,s))){ok=false;break;}
      if(!ok)break;
    }
    if(!ok)continue;
    let o=0;for(let h=0;h<9;h++)if(bs[h]&&((bs[h]>>>9)^dots[bs[h]&511][o]))o|=1<<h;
    num++;if(solutions.length<2)solutions.push({P,C:C.map(x=>x^o)});
  }
 }
 return {m,classes,raw,num,solutions};
}
return [run(1),run(2),run(3)];

}
const out=[chainFull(),chainDefective(),oneLineFull(),oneLineDefective()];
if(JSON.stringify(out)!=="[{\"situations\":1113,\"total\":0},[{\"m\":1,\"classes\":1040,\"raw\":7338240,\"num\":0,\"solutions\":[]},{\"m\":2,\"classes\":1040,\"raw\":1834560,\"num\":0,\"solutions\":[]},{\"m\":3,\"classes\":1017,\"raw\":1793988,\"num\":0,\"solutions\":[]}],{\"modes\":33,\"tries\":931392,\"found\":[]},[{\"m\":1,\"classes\":115,\"raw\":811440,\"num\":0,\"solutions\":[]},{\"m\":2,\"classes\":94,\"raw\":165816,\"num\":0,\"solutions\":[]},{\"m\":3,\"classes\":208,\"raw\":366912,\"num\":0,\"solutions\":[]}]]")throw Error(JSON.stringify(out));
console.log(JSON.stringify(out));
