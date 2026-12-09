'use strict';
const v=x=>[x%3,Math.floor(x/3)%3,Math.floor(x/9)];
const enc=(a,b,c)=>(a%3+3)%3+3*((b%3+3)%3)+9*((c%3+3)%3);
const add=(x,y)=>{let a=v(x),b=v(y);return enc(...a.map((t,i)=>t+b[i]));};
const neg=x=>enc(...v(x).map(t=>-t));
const sub=(x,y)=>add(x,neg(y));
function mul(x,y){let a=v(x),b=v(y),w=[0,0,0,0,0];for(let i=0;i<3;i++)for(let j=0;j<3;j++)w[i+j]+=a[i]*b[j];for(let k=4;k>=3;k--){w[k-3]+=w[k];w[k-2]+=w[k];}return enc(...w);}
const pow=(x,k)=>{let y=1;for(;k;k>>=1,x=mul(x,x))if(k&1)y=mul(y,x);return y;};
const edge=(x,y)=>pow(sub(y,x),13)===1;
const R=n=>Array.from({length:n},(_,i)=>i), eq=(a,b)=>{if(String(a)!==String(b))throw Error(String(a)+' != '+String(b));},ok=x=>{if(!x)throw Error('certificate');};
const comp=(a,b)=>b.map(x=>a[x]), mod=(x,n)=>(x%n+n)%n;
const frob=x=>pow(x,3),rho=x=>sub(1,x),g=x=>rho(frob(x)),L=x=>sub(frob(x),x);
const E=R(27),H=[10,23,14,18,17,26,2];
eq(H.slice().sort((a,b)=>a-b),E.filter(z=>edge(1,z)&&edge(z,0)));
eq(H.map(g),H.slice(1,6).concat([H[0],2]));
eq(H.map(x=>H.filter(y=>edge(x,y)).length),[4,2,4,2,4,2,3]);
eq(L(9),sub(1,3));eq(L(L(9)),2);eq(L(L(L(9))),0);
for(let x of E)for(let y of E)if(edge(x,y))eq(E.filter(z=>edge(y,z)&&edge(z,x)).length,7);
let fl=0;
for(let x of E)for(let y=x+1;y<27;y++)fl+=+(edge(x,y)!==edge(add(x,v(x)[2]),add(y,v(y)[2])));
eq(fl,162);
eq(R(3).map(b=>R(3).map(c=>pow(enc(c,b,1),13))),[[1,2,1],[1,1,2],[1,1,2]]);
const conv=x=>{let [a,b,c]=v(x);return add(add(mul(a,9),mul(b,sub(1,3))),mul(c,2));};
for(let i of E){
 eq(L(conv(i)),conv(3*i%27));
 eq(conv(mod(i+18*i**3,27)),add(conv(i),mul(2,L(L(conv(i))))));
}
{
 const D=new Int32Array(128*7),A=H.map(i=>H.map(j=>edge(i,j)));
 for(let s=1;s<128;s++)for(let v=0;v<7;v++)if(s>>v&1){
  let t=s^(1<<v),z=0;if(!t)z=1;else for(let u=0;u<7;u++)if(A[u][v])z+=D[t*7+u];
  D[s*7+v]=z;
 }
 eq([...D.slice(127*7)].reduce((a,b)=>a+b),99);
 const c=Array(8).fill(0), tri=[];
 for(let i=0;i<7;i++){function f(v,U,k){
  if(k>=3&&A[v][i]){c[k]++;if(k===3)tri.push(U);}
  for(let j=i+1;j<7;j++)if(!(U>>j&1)&&A[v][j])f(j,U|(1<<j),k+1);
 }f(i,1<<i,1);}
 eq(c,[0,0,0,11,18,27,18,9]);let d=0;
 for(let i=0;i<tri.length;i++)for(let j=0;j<i;j++)if(!(tri[i]&tri[j]))d++;
 eq(d,1);eq(1+2*(c[3]+c[5]+c[7])+4*d,99);
}
function adj(u,v){
 if(u===v)return false;let A=u<25,B=v<25,i=Math.floor(u%25/5),a=u%5,j=Math.floor(v%25/5),b=v%5;
 if(A===B)return i===j&&(A?[1,4]:[2,3]).includes(mod(a-b,5));
 return A?b===mod(i*j+a,5):a===mod(i*j+b,5);
}
for(let i of R(50)){
 eq(R(50).filter(j=>adj(i,j)).length,7);
 for(let j=i+1;j<50;j++)eq(R(50).filter(k=>adj(i,k)&&adj(j,k)).length,adj(i,j)?0:1);
}
const ns=R(50).filter(i=>adj(0,i)), fibers=ns.map(n=>R(50).filter(i=>i!==0&&adj(i,n)));
const pins=fibers.map((Q,i)=>i?fibers[0].map(x=>Q.find(y=>adj(x,y))):Q), I=R(6);
const P=R(7).map(i=>R(7).map(j=>i===j?I:pins[i].map(x=>pins[j].findIndex(y=>adj(x,y)))));
const type=p=>{let v=new Set,r=[];for(let i of I)if(!v.has(i)){let j=i,k=0;do{v.add(j);k++;j=p[j];}while(j!==i);r.push(k);}return r.sort((a,b)=>a-b).join('+');};
const mf=p=>p.flatMap((j,i)=>i<j?[i+''+j]:[]).join('-');
const loop=w=>w.slice(1).reduce((p,j,i)=>comp(P[w[i]][j],p),I);
let bank=new Set();
for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)for(let k=j+1;k<7;k++){
 const p=loop([i,j,k,i]);eq(type(p),'2+2+2');if(!i)bank.add(mf(p));
}
eq(bank.size,15);
for(let i of R(7))for(let j of R(7))for(let k of R(7))for(let l of R(7))if(new Set([i,j,k,l]).size===4)eq(type(loop([i,j,k,l,i])),'3+3');
for(let i of R(7))for(let j of R(7))if(i!==j)for(let a of I){
 const z=[P[i][j][a],...R(7).filter(k=>k!==i&&k!==j).map(k=>P[k][j][P[i][k][a]])];eq(new Set(z).size,6);
}
eq(loop([0,3,5,0]),I.map(i=>(i+3)%6));eq(loop([0,2,1,6,0]),I.map(i=>(i+4)%6));
function group(G,n){const id=R(n),S=[id],D=new Set([id.join()]);for(let i=0;i<S.length;i++)for(let g of G){const p=comp(g,S[i]);if(!D.has(p.join())){D.add(p.join());S.push(p);}}return S.length;}
eq(group(P.flat(),6),720);
const Berg=[[[1,-2,2],[2,-1,2],[2,-2,3]],[[1,2,2],[2,1,2],[2,2,3]],[[-1,2,2],[-2,1,2],[-2,2,3]]];
let pentad;
for(const p of [3,5]){
 const S=[], F=R(p), norm=v=>{let a=v.find(x=>x),b=F.find(u=>u*a%p===1);return v.map(x=>x*b%p);};
 for(let a of F)for(let b of F)for(let c of F){const v=[a,b,c];if(v.find(x=>x)===1&&mod(a*a+b*b-c*c,p)===0)S.push(v);}
 const index=v=>S.findIndex(w=>w.join()===v.join());
 const G=Berg.map(A=>S.map(v=>index(norm(A.map(row=>mod(row.reduce((m,w,i)=>m+w*v[i],0),p))))));
 eq(group(G,p+1),p===3?24:60);
 if(p===3){
  const seed=index(norm([3%p,4%p,5%p]));let v=R(4).map(i=>+(i===seed));
  for(let k=0;k<3;k++){const z=[0,0,0,0];for(let a of G)for(let i of R(4))z[a[i]]+=v[i];v=z;}eq(v,[4,8,10,5]);
 }else{
  const orbit=[[1,0,3,2,5,4]], seen=new Set(orbit.map(mf));
  for(let j=0;j<orbit.length;j++)for(const g of G){
    let u=I.map(i=>g[orbit[j][g.indexOf(i)]]),s=mf(u);if(!seen.has(s)){seen.add(s);orbit.push(u);}
  }
  const im=[0,1,2,5,3,4];
  pentad=orbit.map(x=>mf(I.map(i=>im[x[im.indexOf(i)]]))).sort();
  eq(pentad,P[1].slice(2).map(mf).sort());
 }
}
eq(pentad.length,5);
const fs=P[1].slice(2);
function errs(f,z){return I.filter(i=>i<f[i]).map(i=>z[i]+z[f[i]]);}
const z=[0.5,-0.5,0.5,-0.5,0.5,-0.5];
eq(errs(P[1][2],z),[0,0,0]);eq(errs(P[1][6],z),[0,0,0]);
for(const f of fs.filter(x=>x!==P[1][2]&&x!==P[1][6]))eq(errs(f,z).sort((a,b)=>a-b),[-1,0,1]);
const O=x=>(2*x**3+x)/3,T=x=>x*(x+1)/2;
for(let k=2;k<6;k++){let s=3**k,m=(s-1)/2;
 eq(new Set(R(4*s).map(v=>O(3*v)%(4*s))).size,4*s);
 for(let j=0;j<m;j++)eq(O(m-j)+O(m+1+j)-O(m)-O(m+1),4*s*T(j));
}
console.log('Paley closure, HS transport, Berggren pentad and centered Pollock arithmetic passed.');
