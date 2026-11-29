"use strict";
const assert=(p,m="assertion failed")=>{if(!p)throw Error(m)};
function edges(n){return Array.from({length:n},(_,i)=>Array.from({length:i},(_,j)=>[j,i])).flat()}
function testCliques(n){
 const E=edges(n);let certified=0,heavy=0,relevant=0,illustration=null,peeled=0;
 for(let mask=0;mask<2**E.length;mask++){
  const A=Array(n).fill(0);
  E.forEach(([x,y],i)=>{if(mask>>i&1){A[x]|=1<<y;A[y]|=1<<x;}});
  const C=[];
  for(let s=1;s<1<<n;s++){
   if((s&(s-1))===0)continue;
   let common=(1<<n)-1,ok=true;
   for(let x=0;x<n;x++)if(s>>x&1){if(s&~(A[x]|(1<<x))){ok=false;break;}common&=A[x];}
   if(ok&&!common)C.push(s);
  }
  const B=Array(n).fill(0),members=Array.from({length:n},()=>[]);
  function add(x,y){B[x]|=1<<y;B[y]|=1<<x;}
  let D=C.slice(), steps=0;
  // Retain original-graph incidence for direct boundary check when no peeling.
  while(true){
    members.forEach(a=>a.length=0);
    D.forEach(s=>{for(let x=0;x<n;x++)if(s>>x&1)members[x].push(s);});
    const s=D.find(cl=> {
      let pr=0,non=0;
      for(let x=0;x<n;x++)if(cl>>x&1){if(members[x].length===1)pr++;else non++}
      return pr && non<=2;
    });
    if(s===undefined)break;
    const v=members.findIndex(m=>m.length===1 && m[0]===s);
    const w=s^(1<<v);
    add(v,31-Math.clz32(w&-w));
    D=D.filter(t=>t!==s);
    steps++;
  }
  if(D.some(s=>!members.some((m,x)=>(s>>x&1)&&m.length<=2)))continue;
  const usedHeavy=members.some(m=>m.length>2);
  for(const s of D){
    const light=[];
    for(let x=0;x<n;x++)if((s>>x&1)&&members[x].length<=2)light.push(x);
    const x=light[0];
    if(light.length>1){add(x,light[1]);continue}
    const t=members[x].find(w=>w!==s)??0, v=(s&~t)&~(1<<x);
    assert(v);add(x,31-Math.clz32(v&-v));
  }
  for(const [x,y] of E)assert(!(B[x]>>y&1) || !(B[x]&B[y]),'triangle: '+n+':'+mask);
  for(const s of C)assert(B.some((b,x)=>(s>>x&1)&&(b&s)));
  certified++;if(steps)peeled++;
  if(usedHeavy){heavy++;if(D.length>=3){relevant++;illustration??=mask;}}
 }
 return {n,certified,peeled,heavy,relevant,illustration};
}
function testSplits(){
 let tests=0;
 for(let k=2;k<=5;k++){
  const E=edges(k), L=E.length, q=2*L, floor=k>>1;
  for(let mask=0;mask<1<<L;mask++){
   const g=Array(k).fill(0);const internal=[];
   E.forEach(([x,y],i)=>{if(mask>>i&1){g[x]|=1<<y;g[y]|=1<<x;internal.push([x,y]);}});
   const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
   const c4F=E.reduce((s,[x,y])=>{const a=pc(g[x]&g[y]);return s+a*(a-1)/2;},0)/2;
   for(let t=0;t<=2*L;t++){
    const N=k+q, A=Array.from({length:N},()=>new Set());
    const link=(x,y)=>{A[x].add(y);A[y].add(x);};
    internal.forEach(([x,y])=>link(x,y));
    const c=Array(L).fill(0);
    for(let a=0;a<q;a++){
     if(a<t){const j=(a+mask)%L; const [x,y]=E[j];c[j]++;link(x,k+a);link(y,k+a)}
     else link((a+mask)%k,k+a);
    }
    const actual=edges(N).reduce((s,[x,y])=>{
     let a=0;for(const z of A[x])if(A[y].has(z))a++;return s+a*(a-1)/2;
    },0)/2;
    const predicted=c4F+c.reduce((s,b,i)=>s+b*(b-1)/2+b*pc(g[E[i][0]]&g[E[i][1]]),0);
    assert(actual===predicted);
    assert(actual>=t+internal.length-L-floor);
    tests++;
   }
  }
 }
 return tests;
}
console.log({splitChecks:testSplits()});
for(let n=2;n<=6;n++)console.log(testCliques(n));
function field(q,poly,x,y){
 let z=0;
 for(;y;y>>=1){if(y&1)z^=x;x<<=1;if(x&q)x^=poly;}
 return z;
}
function count(A){
 let two=0;
 for(let u=0;u<A.length;u++)for(let v=0;v<u;v++){
  let z=0;for(const w of A[u])if(A[v].has(w))z++;
  two+=z*(z-1)/2;
 }
 return two/2;
}
function polarity(q,poly,k){
 let pts=[];
 for(let x=0;x<q;x++)for(let y=0;y<q;y++)pts.push([1,x,y]);
 for(let x=0;x<q;x++)pts.push([0,1,x]);pts.push([0,0,1]);
 const n=pts.length;
 const G=Array.from({length:n},()=>new Set());
 for(let u=0;u<n;u++)for(let v=0;v<u;v++){
  let r=0;for(let j=0;j<3;j++)r^=field(q,poly,pts[u][j],pts[v][j]);
  if(!r){G[u].add(v);G[v].add(u);}
 }
 const v=pts.findIndex(([x,y,z])=>(x^y^z)===0), N0=[...G[v]];
 const L=edges(k), counts=[];
 assert(N0.length===q && count(G)===0);
 for(let excess=0;excess<=L.length;excess++){
  const A=G.map(row=>new Set(row)), f=[v];
  for(let t=1;t<k;t++){f.push(A.length);A.push(new Set());}
  const link=(x,y)=>{A[x].add(y);A[y].add(x);};
  for(const x of N0)A[x].delete(v);A[v].clear();
  for(let i=0;i+1<k;i+=2)link(f[i],f[i+1]);
  for(let i=0;i<q;i++){
   if(i<L.length+excess){const [x,y]=L[i%L.length];link(f[x],N0[i]);link(f[y],N0[i]);}
   else link(v,N0[i]);
  }
  const e=A.reduce((s,row)=>s+row.size,0)/2;
  assert(e===q*(q+1)**2/2+L.length+(k>>1)+excess);
  assert(count(A)===excess);counts.push(excess);
 }
 return {q,k,counts};
}
console.log(polarity(8,11,3));
console.log(polarity(16,19,4));

