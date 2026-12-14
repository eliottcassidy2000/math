"use strict";

const H=[0,6,14,24,32,42,50,56,60,62,66,72,80,90,92,102,104,114,122,132,134,144,146,156,164,174,182,192,200,210,212,216];
const Z=[-34,-28,-24,-18,-10,-6,224,234,240,242,246,252,254,260,266,270,276,284];
const mod=(x,p)=>(x%p+p)%p;
function primeRows(Y) {
 const composite=new Uint8Array(Y+1),out=[];
 for(let p=2;p<=Y;p++)if(!composite[p]){
  for(let q=p*p;q<=Y;q+=p)composite[q]=1;
  const used=new Set(H.map(x=>mod(x,p)));
  out.push([p-used.size,Z.map(x=>used.has(mod(x,p))?-1:mod(x,p))]);
 }
 return out;
}
function pair(m,x,y){m=BigInt(m);
 if(x<0||y<0)return [1n,1n];
 return x===y?[m,m-1n]:[m*(m-2n),(m-1n)**2n];
}
function triple(m,x,y,z){m=BigInt(m);
 if(x<0||y<0||z<0)return [1n,1n];
 const n=new Set([x,y,z]).size;
 return n===1?[m-1n,m]:n===2?[(m-1n)**2n,m*(m-2n)]:[(m-3n)*(m-1n)**3n,m*(m-2n)**3n];
}
function actual(m,x,y,z){m=BigInt(m);
 const newR=[x,y,z].filter(a=>a>=0),r=newR.length,c=new Set(newR).size;
 return r===0?[1n,1n]:[m**BigInt(r-1)*(m-BigInt(c)),(m-1n)**BigInt(r)];
}

function cert(Y){
 const P=primeRows(Y),S=10n**24n, rows=[],lowerP=BigInt(Y-33),lowerT=BigInt(Y-34)**2n;
 function make(){return [S,S]}
 function step(I,[u,v]){
  if(u===v)return;
  const a=BigInt(u),b=BigInt(v);
  I[0]=I[0]*a/b; I[1]=(I[1]*a+b-1n)/b;
 }
 function sign(I,n,d){
  if(I[0]*n>S*d)return 1;
  if(I[1]<S)return -1;
  throw Error("unresolved "+I);
 }
 const p3=[lowerP-3n,lowerP], t3=[lowerT-1n,lowerT], total=[p3[0]*t3[0],p3[1]*t3[1]];
 const cp=[(lowerP-1n)*t3[0],lowerP*t3[1]];
 for(let i=0;i<18;i++)for(let j=i+1;j<18;j++)for(let k=j+1;k<18;k++){
  const I=make(),A=make(),P3=make(),pairs=Array.from({length:3},make),cond=Array.from({length:3},make);
  for(const [m,M] of P){
   const [x,y,z]=[M[i],M[j],M[k]], tf=triple(m,x,y,z);
   step(I,tf);step(A,actual(m,x,y,z));
   for(const [l,pf] of [[0,pair(m,x,y)],[1,pair(m,x,z)],[2,pair(m,y,z)]]){
    step(P3,pf);step(pairs[l],pf);step(cond[l],pf);step(cond[l],tf);
   }
  }
  rows.push([i,j,k,sign(I,...t3),sign(A,...total),sign(P3,...p3),...pairs.map(z=>sign(z,lowerP-1n,lowerP)),...cond.map(z=>sign(z,...cp))]);
 }
 return rows;
}

const rows=cert(10000);
const T=x=>x.slice(0,3).map(j=>Z[j]).join(",");
const F=rows.filter(x=>x[4]!==x[5]).map(T);
const C=rows.flatMap(x=>x.slice(6,9).map((y,i)=>[T(x),i,y,x[9+i]])).filter(z=>z[2]!==z[3]);
const positives=[3,4,5].map(i=>rows.filter(x=>x[i]===1).length);
if(rows.length!==816||positives.join()!=="76,86,84"
 ||F.join(";")!=="-34,-28,240;-34,234,246"
 ||JSON.stringify(C)!=='[["-34,-18,240",1,-1,1],["-34,224,240",1,-1,1]]')throw Error("census");
console.log({positives,F,C});
