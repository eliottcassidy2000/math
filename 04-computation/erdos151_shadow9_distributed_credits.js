// Node.js. Core tests are from the 66b7678 shadow-nine proof.



const C=n=>n*(n-1)/2, U=[0,0,1,2,4,5,7,9,12,14];
function residual(t,u,loss=0){
 const R=[];
 for(let e=Math.ceil(t/2);e<=C(t);e++)for(let w=0;w<=Math.min(t,u);w++){
  const x=t-w,L=Math.min(t*t,8*t)-loss-2*e,T=Math.max(0,3*u-2*w-L);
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





function typed(n,u,E,L,cut=true){
 const pc=x=>x.toString(2).replaceAll('0','').length,C=x=>x*(x-1)/2,U=[0,0,1,2,4,5,7,9,12,14];
 const A=Array(n).fill(0);for(const [a,b] of E){A[a]|=1<<b;A[b]|=1<<a;}
 const total=L.reduce((s,x)=>s+x,0);let rows=[];
 for(let mask=0;mask<1<<n;mask++){
  const w=pc(mask),x=n-w;if(w>u||total<2*u-w)continue;
  const P=[],N=[];for(let i=0;i<n;i++)((mask>>i)&1?P:N).push(i);
  if(P.some(i=>L[i]===0))continue;
  const S=P.reduce((s,i)=>s+L[i]-1,0),X=N.reduce((s,i)=>s+L[i],0);
  const p=E.filter(([a,b])=>(mask>>a&1)&&(mask>>b&1)).length,b=E.filter(([a,b])=>(mask>>a&1)!==(mask>>b&1)).length,g=E.length-p-b;
  let V=w*x-b;
  if(cut){
   // Bipartite max-flow via all cuts. Given source-side simple subset B,
   // each nonsimple site is placed on its cheaper side.
   for(let a=mask;;a=(a-1)&mask){
     let cap=P.reduce((s,i)=>s+((a>>i&1)?0:L[i]-1),0);
     for(const j of N) cap+=Math.min(L[j],pc(a&~A[j]));
     V=Math.min(V,cap);if(!a)break;
   }
  }
  let Emax=-1;
  for(let h=0;h<=Math.min(U[w],C(w)-p,Math.floor(S/2));h++){
   let q=Math.min(V,S-2*h,X);
   let int=Math.min(C(x)+Math.min(x>>1,C(x)-g),Math.floor((X-q)/2));
   Emax=Math.max(Emax,h+q+int);
  }
  const demand=3*u-2*w-total;
  if(Emax>=demand)rows.push({mask,w,Emax,demand});
 }
 return rows;
}

function exact(n,u,E,L){
 const U=[0,0,1,2,4,5,7,9,12,14],C=(p)=>p*(p-1)/2;
 const ell=Array.from({length:n},()=>Array(n).fill(0));
 for(const [a,b] of E)ell[a][b]=ell[b][a]=1;
 const out=[],total=L.reduce((s,v)=>s+v,0),pick=(m,i)=>(m>>i)&1;
 for(const {mask,w,demand} of typed(n,u,E,L)){
  const P=[],N=[];for(let i=0;i<n;i++)(pick(mask,i)?P:N).push(i);
  const cap=L.map((v,i)=>v-pick(mask,i)),repeat=new Uint8Array(n),H=Array(n).fill(0);
  const S=P.flatMap((i,a)=>P.slice(a+1).filter(j=>!ell[i][j]).map(j=>[i,j]));
  const T=N.flatMap((i,a)=>N.slice(a+1).map(j=>[i,j]));
  const codeg=Array.from({length:n},()=>new Uint8Array(n));
  const bcap=()=>{let best=Infinity;for(let a=mask;;a=(a-1)&mask){
   let z=0;for(const i of P)if(!pick(a,i))z+=cap[i];
   for(const j of N)z+=Math.min(cap[j],P.filter(i=>pick(a,i)&&!ell[i][j]).length);
   best=Math.min(best,z);if(!a)return best;
  }};

  function tail(k,m){
    if(m+bcap()>=demand)return true;
    if(k===T.length)return false;
    if(m+T.length-k+Math.floor(N.filter(i=>!repeat[i]).length/2)+bcap()<demand)return false;
    const [a,b]=T[k];
    for(let take=Math.min(2,cap[a],cap[b]);take>=0;take--){
      if(take===2&&(ell[a][b]||repeat[a]||repeat[b]))continue;
      cap[a]-=take;cap[b]-=take;if(take===2)repeat[a]=repeat[b]=1;
      const ok=tail(k+1,m+take);
      cap[a]+=take;cap[b]+=take;if(take===2)repeat[a]=repeat[b]=0;
      if(ok)return true;
    }return false;
  }
  function simple(k,m){
   if(k===S.length||m===U[w])return tail(0,m);
   const [a,b]=S[k];if(cap[a]&&cap[b]&&!(H[a]&H[b])){
    const X=P.filter(i=>pick(H[a],i)),Y=P.filter(i=>pick(H[b],i));
    if(!X.some(i=>codeg[i][b]>=2)&&!Y.some(i=>codeg[i][a]>=2)){
      for(const i of X){codeg[i][b]++;codeg[b][i]++;}for(const i of Y){codeg[i][a]++;codeg[a][i]++;}
      H[a]^=1<<b;H[b]^=1<<a;cap[a]--;cap[b]--;
      const ok=simple(k+1,m+1);
      H[a]^=1<<b;H[b]^=1<<a;cap[a]++;cap[b]++;
      for(const i of X){codeg[i][b]--;codeg[b][i]--;}for(const i of Y){codeg[i][a]--;codeg[a][i]--;}
      if(ok)return true;
    }
   }return simple(k+1,m);
  }
  if(simple(0,0))out.push(mask);
 }return out;
}
function check(w,u,CAP,live){const D=0;
 const uv=[[0,1],[0,2],[3,4],[5,6]], L=Array.from({length:7},(_,i)=>uv.flatMap(p=>p.includes(i)?p.filter(x=>x!==i):[]));
 const max=[0,0,1,2,4,5,7,9,12,14],B=(s)=>{const q=s/w|0;return w*q*(q-1)/2+(s%w)*q;};
 let rows=0,min=Infinity,packs={};
 for(let mask=0;mask<128;mask++){
  const S=L.map((_,i)=>i).filter(i=>mask>>i&1),X=L.map((_,i)=>i).filter(i=>!(mask>>i&1));
  if(S.length!==w||!live.includes(mask))continue;
  for(let def=-1;def<(D?9:0);def++){
   if(D&&def<0)continue;
   const cap=X.map(x=>CAP[x]);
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
   const limS=S.map(s=>CAP[s]-1);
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
    if(E+baseq.slice(i).reduce((s,x,j)=>s+Math.min(x,cap[i+j]),0)+F+max[w]<3*u-CAP.reduce((s,x)=>s+x,0)-2*w)return;
    if(i<X.length){for(let q=0;q<=Math.min(cap[i],w-L[X[i]].filter(z=>mask>>z&1).length);q++){qn[i]=q;mixed(i+1,E+q);}return;}
    const h=Math.max(0,3*u-CAP.reduce((s,x)=>s+x,0)-2*w-E-F);
    if(h>max[w])return;
    let cost=B(2*h)+2*h;
    const f=Array.from(qn).sort((a,b)=>b-a);
    for(let k=0;k<f.length;k++)cost+=f[k]*(f[k]-1)/2-(k>=2?Math.floor(f[k]*f[k]/4):Math.min(h,Math.floor(f[k]*f[k]/4)));
    for(let k=0;k<p.length;k++){const [a,b]=p[k];if(count[k]===1)cost+=Math.max(0,qn[a]+qn[b]-w);if(count[k]===2)cost+=qn[a]+qn[b];}
    if(cost<min)min=cost;
    
    for(let i=0;i<p.length;i++)if(count[i]){const [a,b]=p[i],z=Math.max(0,qn[a]+qn[b]-w);}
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




const LINK=[[0,1],[0,2],[3,4],[5,6]],base=[5,6,6,6,6,6,6],out=[];
const V=[];
for(let a=0;a<=3;a++)for(let b=0;b<=3-a;b++)for(let c=0;c<=3-a-b;c++)for(let d=0;d<=3-a-b-c;d++)for(let e=0;e<=3-a-b-c-d;e++)for(let f=0;f<=3-a-b-c-d-e;f++){
 const g=3-a-b-c-d-e-f;
 if(b>c||d>e||f>g||d>f||d===f&&e>g)continue;
 V.push([a,b,c,d,e,f,g]);
}
for(const D of V){const CAP=base.map((v,i)=>v-D[i]),live=exact(7,21,LINK,CAP);
 let rows=0;
 for(const w of new Set(live.map(x=>x.toString(2).replaceAll("0","").length))) rows+=check(w,21,CAP,live).rows;
 out.push([D.join(""),live.length,rows]);
}

const R=residual(7,21,2).filter(x=>x[0]!==4);
if(JSON.stringify(R)!=="[[5,5,4,0,1,5,10,1,16]]")throw Error("two-credit extra link");
if(out.length!==20||out.some(x=>x[2])||out.reduce((s,x)=>s+x[1],0)!==239)throw Error(JSON.stringify(out));
