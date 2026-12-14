
const C=n=>n*(n-1)/2, U=[0,0,1,2,4,5,7,9,12,14];
function residual(t,u,loss=0){
 const R=[];
 for(let e=Math.ceil(t/2);e<=C(t);e++)for(let w=0;w<=Math.min(t,u);w++){
  const x=t-w,L=8*t-2*e-loss,T=Math.max(0,3*u-2*w-L);
  if(L<2*u-w)continue;
  for(let a=0;a<=Math.min(e,C(w));a++)for(let b=0;b<=Math.min(e-a,w*x);b++){
   const c=e-a-b;
   if(c>C(x)||2*a+b<w||2*c+b<x)continue;
   const S=7*w-2*a-b,X=8*x-2*c-b;
   for(let h=0;h<=Math.min(U[w],C(w)-a,Math.floor(S/2));h++)
    for(let q=0;q<=Math.min(w*x-b,S-2*h,X);q++){
    const g=Math.min(C(x)+Math.min(Math.floor(x/2),C(x)-c),Math.floor((X-q)/2));
    if(h+q+g>=T)R.push([e,w,a,b,c,h,q,g,T]);
   }
  }
 }
 return R;
}


const G=residual(7,25,0),Q=residual(8,30,0);if(G.length!==6||G.some(v=>v[0]!==4||v[1]<3||v[1]>4)||JSON.stringify(Q)!=="[[4,4,2,0,2,4,16,6,26]]")throw Error("contact rows");


function shadowFive(w,D){
 const uv=[[0,1],[0,2],[3,4],[5,6]], L=Array.from({length:7},(_,i)=>uv.flatMap(p=>p.includes(i)?p.filter(x=>x!==i):[]));
 const max=[0,0,1,2,4,5,7,9,12,14],B=(s)=>{const q=s/w|0;return w*q*(q-1)/2+(s%w)*q;};
 let rows=0,min=Infinity,packs={};
 for(let mask=0;mask<128;mask++){
  const S=L.map((_,i)=>i).filter(i=>mask>>i&1),X=L.map((_,i)=>i).filter(i=>!(mask>>i&1));
  if(S.length!==w)continue;
  for(let def=-1;def<(D?9:0);def++){
   if(D&&def<0)continue;
   const cap=X.map(x=>8-L[x].length-(def===x));
   const p=[];X.forEach((a,i)=>X.forEach((b,j)=>{if(i<j)p.push([i,j,L[a].includes(b)]);}));
   let count=new Int8Array(p.length),qn=new Int8Array(X.length);
   const baseq=X.map(x=>w-L[x].filter(z=>mask>>z&1).length);
   function mixed(i,E){
    const F=count.reduce((s,x)=>s+x,0);
    if(E+baseq.slice(i).reduce((s,x,j)=>s+Math.min(x,cap[i+j]),0)+F+max[w]<27+D-2*w)return;
    if(i<X.length){for(let q=0;q<=Math.min(cap[i],w-L[X[i]].filter(z=>mask>>z&1).length);q++){qn[i]=q;mixed(i+1,E+q);}return;}
    const h=Math.max(0,27+D-2*w-E-F);
    if(h>max[w])return;
    let cost=B(2*h)+2*h;
    const f=Array.from(qn).sort((a,b)=>b-a);
    for(let k=0;k<f.length;k++)cost+=f[k]*(f[k]-1)/2-(k>=2?Math.floor(f[k]*f[k]/4):Math.min(h,Math.floor(f[k]*f[k]/4)));
    for(let k=0;k<p.length;k++){const [a,b]=p[k];if(count[k]===1)cost+=Math.max(0,qn[a]+qn[b]-w);if(count[k]===2)cost+=qn[a]+qn[b];}
    if(cost<min)min=cost;
    if(cost>8*w)return;
    for(let i=0;i<p.length;i++)if(count[i]){const [a,b]=p[i],z=Math.max(0,qn[a]+qn[b]-w);if(h>Math.floor(w*w/4)||w===4&&h===4&&z>=3||h>0&&z===w)return;}
    rows++;
    const key=[h,E,F,...qn.slice().sort()].join("/");
    if(!packs[key])packs[key]={n:0,example:{S,X,def,cap:[...cap],qn:[...qn],p,count:[...count],cost}};
    packs[key].n++;
   }
   function rec(k,dups){
    if(k===p.length){mixed(0,0);return;}
    const [a,b,adj]=p[k],mask2=(1<<a)|(1<<b);
    for(let c=0;c<=Math.min(cap[a],cap[b],adj||dups&mask2?1:2);c++){
     count[k]=c;cap[a]-=c;cap[b]-=c;rec(k+1,c===2?dups|mask2:dups);cap[a]+=c;cap[b]+=c;
    }
   }
   rec(0,0);
  }
 }
 return {rows,min,packs};
}


const out=[shadowFive(3,0),shadowFive(4,0)];if(out.some(x=>x.rows!==0)||out.map(x=>x.min).join()!=="29,30")throw Error(JSON.stringify(out));console.log(out);