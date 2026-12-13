"use strict";
// Run with node span_six_fixed_order_exact_20261213.js (no dependencies).
const makeWeights = (s)=>{
 const r=s-1,banks=Array.from({length:s},()=>[]), add=(x,d,id)=>{for(let i=0;i<s;i++)if(x<=i&&i<x+d)banks[i].push(id);};
 let k=0;for(let d=2;d<s;d++)for(let x=1-d;x<s;x++)add(x,d,k++);
 const W=new Array(1<<(2*r));
 for(let j=0;j<2*r;j++)add(j<r?j-r:j-r+1,s,k++);
 for(let m=0;m<W.length;m++){
   const a=banks.map(b=>b.filter(e=>e<k-2*r||(m&(1<<(e-k+2*r)))));
   let w=0;for(let T=1;T<(1<<s);T++){
     const parent=Array.from({length:s},(_,i)=>i),root=(i)=>{while(parent[i]!==i)i=parent[i];return i;};
     const owner=new Int16Array(k).fill(-1);let u=0,c=0;
     for(let i=0;i<s;i++)if(T&(1<<i)){c++;for(const e of a[i]){
       if(owner[e]<0){owner[e]=i;u++;}else{const p=root(owner[e]),q=root(i);if(p!==q){parent[p]=q;c--;}}
     }}
     w+=(T.toString(2).replace(/0/g,"").length%2?1:-1)*2**(k-u+c);
   }
   W[m]=w;
 }
 return {W,k};
};
const graph = (r,W)=>{
 const P=[], M=[], fac=[1];for(let i=0;i<r;i++){M.push(fac.at(-1));fac.push(fac.at(-1)*(i+2));}
 const H=fac.at(-1), pow=(u,b)=>u.reduce((a,c)=>a*b+c,0);
 function rec(p,a){if(!a.length)P.push(p);else for(let i=0;i<a.length;i++)rec([...p,a[i]],a.filter((_,j)=>i!==j));}
 rec([],Array.from({length:r},(_,i)=>i));const map=new Map(P.map((p,i)=>[pow(p,r),i])),size=P.length*H,q=r+1;
 const dest=new Int32Array(size*q),cost=new Float64Array(size*q),masks=new Uint16Array(size*q);
 for(let i=0;i<P.length;i++){
   const B=P[i],pr=B.map((_,j)=>B.slice(0,j+1).filter(x=>x<B[0]).length),Bm=B.slice(1).reduce((a,x,j)=>a+((x<B[0])?1<<(r+j):0),0);
   const newp=[];
   for(let a=0;a<=r;a++){
     const m=B.map(x=>x+ +(x>=a));const v=m[0], L=m.slice(1).concat(a).map(x=>x- +(x>v));newp.push(map.get(pow(L,r))*H+v*M[r-1]);
   }
   for(let j=0;j<H;j++){
     let L=j,Sh=0,mask=Bm;
     for(let t=0;t<r;t++){
       const u=L%(t+2);L=(L-u)/(t+2);const small=+(pr[t]<u);
       if(!small)mask|=1<<t;
       if(t)Sh+=(u-small)*M[t-1];
     }
     for(let a=0;a<q;a++){
       const z=(i*H+j)*q+a, m=mask|((a<=B[0])?1<<(2*r-1):0);dest[z]=newp[a]+Sh;cost[z]=W[m];masks[z]=m;
     }
   }
 }
 return {dest,cost,masks,size,q,tot:dest.length,P,H};
};
const assert=(ok,msg)=>{if(!ok)throw Error(msg);};
for(const [s,den,num,K] of [[3,1,146,8],[4,2,25409,17],[5,5,18476382,29],[6,10,40260452044,44]]){
  const {W,k}=makeWeights(s), g=graph(s-1,W);
  assert(k===K,"wrong number of bits");
  const p=new Float64Array(g.size);
  const from=e=>Math.floor(e/g.q);
  const reduced=e=>den*g.cost[e]-num;
  let passes=0;
  for(;passes<25;passes++){
    let changed=false;
    for(let e=0;e<g.tot;e++){
      const x=p[from(e)]+reduced(e);
      assert(Number.isSafeInteger(x),"integer range exceeded");
      if(x<p[g.dest[e]]){p[g.dest[e]]=x;changed=true;}
    }
    if(!changed)break;
  }
  assert(passes<25,"potential did not stabilize");
  for(let e=0;e<g.tot;e++)
    assert(p[g.dest[e]]<=p[from(e)]+reduced(e),"bad edge inequality "+e);
  if(s===6){
    const edges=[278204,391317,418127,3595,143131,278024,391269,418108,4308,143995];
    assert(g.size===86400&&g.tot===518400,"wrong graph size");
    for(let i=0;i<edges.length;i++)
      assert(g.dest[edges[i]]===from(edges[(i+1)%edges.length]),"open cycle");
    assert(edges.reduce((sum,e)=>sum+reduced(e),0)===0,"cycle does not meet the bound");
    console.log({cycle:edges,masks:edges.map(e=>g.masks[e])});
  }
  console.log({s,K,states:g.size,edges:g.tot,passes,rate:num/den/2**K});
}
