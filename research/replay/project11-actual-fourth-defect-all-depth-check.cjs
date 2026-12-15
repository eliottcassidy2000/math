// Adapted from the project's mod-25 replay; see the all-depth decoder proof.
const mod=(x,m)=>((x%m)+m)%m, V=(...v)=>Array.from({length:5},(_,i)=>v[i]||0), add=(x,y,m=25)=>x.map((v,i)=>mod(v+y[i],m)), mul=(x,y,m=25)=>{
 const a=Array(9).fill(0);for(let i=0;i<5;i++)for(let j=0;j<5;j++)a[i+j]+=x[i]*y[j];for(let i=8;i>=5;i--){a[i-5]+=a[i];a[i-4]+=a[i];}return a.slice(0,5).map(x=>mod(x,m));
}, scale=(a,c,m=25)=>a.map(x=>mod(c*x,m)),
 ev=(a,x,m=25)=>a.slice().reverse().reduce((b,c)=>add(mul(b,x,m),V(c),m),V()),
 eq=(a,b)=>a.every((x,i)=>x===b[i]),
 tr=a=>{let s=V();for(let j=0;j<5;j++)s=add(s,ev(a,V(j,1),5),5);return s;};



function fixture(k){
 const M=5**k,Y=V(0,1);
 let w=2;for(let d=5;d<M;d*=5){for(let h=0;h<5;h++)if(((w+h*d)**2+1)%(5*d)===0){w+=h*d;break;}}
 let S=V(1,1);for(let i=1;i<k;i++){let a=V(1);for(let j=0;j<5;j++)a=mul(a,S,M);a=add(a,scale(add(S,V(1),M),-1,M),M);S=add(S,a,M);}
 const Ss=[Y,S,ev(S,S,M),ev(S,ev(S,S,M),M)],wts=[1,w,-w,-1];
 function op(y,j){
  const ys=Ss.map(s=>ev(y,s,M)),D=add(ys[1],scale(ys[0],-1,M),M), t=add(V(1),scale(D,-1,M),M);let b=V(1), c=V(1);
  for(let i=1;i<k;i++){c=mul(c,t,M);b=add(b,c,M);}
  const r=mul(add(ys[j],scale(ys[0],-1,M),M),b,M);
  return v=>{
   const x=Ss.map((s,l)=>scale(ev(v,s,M),wts[l],M));
   return add(add(x[j],scale(x[0],-1,M),M),scale(mul(r,add(x[1],scale(x[0],-1,M),M),M),-1,M),M);
  };
 }
 const unitInv=a=>{let [x,y,b,d]=[1,0,a,M];while(d){let q=Math.floor(b/d);[b,d]=[d,b-q*d];[x,y]=[y,x-q*y];}if(b!==1)throw Error("not a unit");return mod(x,M);};
 function solve(a,b,t){
  const y=V(0,1,5*a,5*t,5*b),A=Array.from({length:5},(_,i)=>{const v=V();v[i]=1;return op(y,2)(v)});
  const B=Array.from({length:5},(_,row)=>[...A.slice(1).map(col=>col[row]),mod(-A[0][row],M)]);
  for(let c=0;c<4;c++){
   let r=B.findIndex((row,i)=>i>=c&&row[c]%5!==0);
   if(r<0)throw Error("no rank");
   [B[r],B[c]]=[B[c],B[r]];const u=unitInv(B[c][c]);B[c]=B[c].map(x=>mod(x*u,M));
   for(let i=0;i<5;i++)if(i!==c){let a=B[i][c];B[i]=B[i].map((x,j)=>mod(x-a*B[c][j],M));}
  }
  const v=V(1,...B.slice(0,4).map(row=>row[4]));const g=B[4][4];
  return {g,y,v,E:op(y,3)(v).map(x=>x/5)};
 }
 return {solve,M};
}

function checks(){

for(let a=0;a<5;a++)for(let b=0;b<5;b++)for(let t=0;t<5;t++){let {g,E}=fixture(4).solve(a,b,t);if(g%25||g/25%5!==mod(2*b*b-t,5)||!eq(E.map(x=>x%5),V(mod(3*t+2*b,5),mod(2*b+2,5),1)))throw Error([a,b,t,g,E]);}
function read(k,a,b){
 let t=mod(2*b*b,5);for(let j=2;j<=k-2;j++){const q=5**(j-1),f=fixture(j+2);const hits=[0,1,2,3,4].filter(i=>!f.solve(a,b,t+i*q).g);if(hits.length!==1)throw Error([k,a,b,t,hits]);t+=q*hits[0];}
 const {g,E}=fixture(k).solve(a,b,t);if(g)throw Error([g]);return E;
}
let checks=0;
for(let k=4;k<=6;k++)for(let b=0;b<25;b++)for(let a=0;a<10;a++){
 let e=read(k,a,b); for(const i of [1,2]) {
  const n=k-1, h=n-i, shift=5**h; const f=read(k,a+shift,b),r=read(k,a,b+shift);
  const v=x=>{if(!x)return Infinity;let l=0;while(x%5===0){x/=5;l++;}return l;};
  if(Math.min(v(f[1]-e[1]),v(f[3]-e[3]),n)!==Math.min(n,h+1)||Math.min(v(r[1]-e[1]),v(r[3]-e[3]),n)!==h) throw Error([k,a,b,i,e,f,r]);
  checks+=2;
 }}
return checks;
}
console.log({checks:checks()});
