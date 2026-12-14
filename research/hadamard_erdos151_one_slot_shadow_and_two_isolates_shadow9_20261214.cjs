


const C=n=>n*(n-1)/2, U=[0,0,1,2,4,5,7,9,12,14];
function residual(t,u,loss=0){
 const R=[];
 for(let e=Math.ceil(t/2);e<=C(t);e++)for(let w=0;w<=Math.min(t,u);w++){
  const x=t-w,L=Math.min(t,8)*t-loss-2*e,T=Math.max(0,3*u-2*w-L);
  if(L<2*u-w)continue;
  for(let a=0;a<=Math.min(e,C(w));a++)for(let b=0;b<=Math.min(e-a,w*x);b++){
   const c=e-a-b;
   if(c>C(x)||2*a+b<w||2*c+b<x)continue;
   const S=Math.min((t-1)*w-2*a-b,7*w-2*a-b),X=Math.min(t*x-2*c-b,8*x-2*c-b);
   for(let h=0;h<=Math.min(U[w],C(w)-a,Math.floor(S/2));h++)
    for(let q=0;q<=Math.min(w*x-b,S-2*h,X);q++){
    const g=Math.min(C(x)+Math.min(Math.floor(x/2),C(x)-c),Math.floor((X-q)/2));
    if(h+q+g>=T)R.push([e,w,a,b,c,h,q,g,T]);
   }
  }
 }
 return R;
}




const a=residual(7,21,3),b=residual(8,29,1);if(a.length!==19||a.some(x=>x[0]!==4||x[1]<4||x[1]>5)||b.length!==19||b.some(x=>x[0]!==4||x[1]<3||x[1]>6))throw Error('coarse gate');


function check(t,u,uv,w,loss=0){const D=0, need=3*u-(t*t-2*uv.length-loss);
 const L=Array.from({length:t},(_,i)=>uv.flatMap(p=>p.includes(i)?p.filter(x=>x!==i):[]));
 const max=[0,0,1,2,4,5,7,9,12,14],B=(s)=>{const q=s/w|0;return w*q*(q-1)/2+(s%w)*q;};
 let rows=0,min=Infinity,packs={};
 for(let mask=0;mask<(1<<t);mask++){
  const S=L.map((_,i)=>i).filter(i=>mask>>i&1),X=L.map((_,i)=>i).filter(i=>!(mask>>i&1));
  if(S.length!==w)continue;
  for(let def=-1;def<(D?9:0);def++){
   if(D&&def<0)continue;
   const cap=X.map(x=>t-L[x].length-(def===x));
   const p=[];X.forEach((a,i)=>X.forEach((b,j)=>{if(i<j)p.push([i,j,L[a].includes(b)]);}));
   let count=new Int8Array(p.length),qn=new Int8Array(X.length);
   const grids=[], pairs=[];
   for(let i=0;i<w;i++)for(let j=i+1;j<w;j++)pairs.push([i,j]);
   const size=m=>{let k=0;for(;m;m&=m-1)k++;return k;};
   for(let g=0;g<1<<pairs.length;g++){
    const A=Array(w).fill(0);
    pairs.forEach(([i,j],k)=>{if(g>>k&1){A[i]|=1<<j;A[j]|=1<<i;}});
    if(pairs.some(([i,j],k)=>(g>>k&1)&&!!(A[i]&A[j])))continue;
    let allow=g;for(let k=0;k<pairs.length;k++){const [i,j]=pairs[k];if(L[S[i]].includes(S[j]))allow&=~(1<<k);}
    for(let h=allow;;h=(h-1)&allow){
     const e=size(h);
     if(e){
      const B=Array(w).fill(0);pairs.forEach(([i,j],k)=>{if(h>>k&1){B[i]|=1<<j;B[j]|=1<<i;}});
      if(!pairs.some(([i,j])=>size(B[i]&B[j])>=3))
       grids.push({G:A,B,e,g:size(g),H:h,J:g,W:B.reduce((s,d)=>{const r=size(d);return s+r*(r-1)/2;},0)});
     }else grids.push({G:A,B:Array(w).fill(0),e:0,g:size(g),H:0,J:g,W:0});
     if(!h)break;
    }
   }
   const limS=S.map(s=>t-L[s].length-1);
   const totalMasks=X.map(x=>Array.from({length:1<<w},(_,i)=>i).filter(i=>S.every((s,j)=>!(i>>j&1)||!L[x].includes(s))));
   const binom=k=>k*(k-1)/2;
   const inner=(bits,A)=>{let d=0;for(let i=0;i<w;i++)if(bits>>i&1)d+=size(A[i]&bits);return d/2;};
   let tight=[];
   function exact(h){
    const tm=Array.from(qn,(q,i)=>totalMasks[i].filter(m=>size(m)===q));
    for(const {G,B,e,g,H,J,W} of grids){
     if(e<h||e>max[w]||W+2*g>8*w)continue;
     const T=[],used=B.map(size);
     if(used.some((n,i)=>n>limS[i]))continue;
     const go=(i,bill)=>{
      if(bill>8*w)return;
      if(i===X.length){if(tight.length<2)tight.push({S,X,H,J,T:[...T],count:[...count],bill});return true;}
      for(const bits of tm[i]){
       let b=bill+binom(qn[i])-inner(bits,G)+2*inner(bits,B);
       let ok=true;
       for(let k=0;k<p.length;k++){
        const [a,j]=p[k];if(j!==i||!count[k])continue;
        const inter=T[a]&bits;if(inner(inter,G)){ok=false;break;}
        b+=count[k]===2?qn[a]+qn[j]:size(inter);
       }
       if(!ok||b>8*w||used.some((x,j)=>(bits>>j&1)&&x===limS[j]))continue;
       for(let j=0;j<w;j++)used[j]+=bits>>j&1;
       T.push(bits);const val=go(i+1,b);T.pop();for(let j=0;j<w;j++)used[j]-=bits>>j&1;
       if(val)return true;
      }
     };
     if(go(0,W+2*g))return true;
    }
    return false;
   }

   const baseq=X.map(x=>w-L[x].filter(z=>mask>>z&1).length);
   function mixed(i,E){
    const F=count.reduce((s,x)=>s+x,0);
    if(E+baseq.slice(i).reduce((s,x,j)=>s+Math.min(x,cap[i+j]),0)+F+max[w]<need-2*w)return;
    if(i<X.length){for(let q=0;q<=Math.min(cap[i],w-L[X[i]].filter(z=>mask>>z&1).length);q++){qn[i]=q;mixed(i+1,E+q);}return;}
    const h=Math.max(0,need-2*w-E-F);
    if(h>max[w])return;
    let cost=B(2*h)+2*h;
    const f=Array.from(qn).sort((a,b)=>b-a);
    for(let k=0;k<f.length;k++)cost+=f[k]*(f[k]-1)/2-(k>=2?Math.floor(f[k]*f[k]/4):Math.min(h,Math.floor(f[k]*f[k]/4)));
    for(let k=0;k<p.length;k++){const [a,b]=p[k];if(count[k]===1)cost+=Math.max(0,qn[a]+qn[b]-w);if(count[k]===2)cost+=qn[a]+qn[b];}
    if(cost<min)min=cost;
    if(cost>8*w)return;
    for(let i=0;i<p.length;i++)if(count[i]){const [a,b]=p[i],z=Math.max(0,qn[a]+qn[b]-w);if(w===4&&h===4&&z>=3||h>0&&z===w)return;}
    if(!exact(h))return;
    rows++;
    const key=[h,E,F,...qn.slice().sort()].join("/");
    if(!packs[key])packs[key]={n:0,example:{S,X,def,cap:[...cap],qn:[...qn],p,count:[...count],cost,tight}};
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


const Q=[[7,21,[[0,1],[0,2],[3,4],[5,6]],3,[4,5]],[8,29,[[0,1],[2,3],[4,5],[6,7]],1,[3,4,5,6]]];
let out=[];for(const [t,u,F,loss,W] of Q)for(const w of W){const r=check(t,u,F,w,loss);if(r.rows)throw Error(JSON.stringify({t,w,r}));out.push([t,w,r.rows]);}console.log(out);