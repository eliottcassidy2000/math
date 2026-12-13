
function setup(n){
 const ps=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)ps.push([i,j]);
 let P=Array.from({length:n},(_,v)=>{let list=[];function go(a,b){if(!b.length){list.push(a);return;}for(let i=0;i<b.length;i++)go(a.concat(b[i]),b.filter((_,j)=>j!==i))}go([],Array.from({length:n},(_,i)=>i).filter(i=>i!==v));return list});
 const C=Array.from({length:n+1},(_,i)=>Array.from({length:n+1},(_,j)=>{if(j>i)return 0;let x=1;for(let k=0;k<j;k++)x=x*(i-k)/(k+1);return Math.round(x);}));
 function arcs(mask){let A=new Uint16Array(n),d=new Uint8Array(n);for(let [k,[i,j]] of ps.entries()){let u=mask>>k&1?i:j,v=u===i?j:i;A[u]|=1<<v;d[u]++}return [A,d]}
 function H(A){let a=new Uint32Array((1<<n)*n);for(let i=0;i<n;i++)a[(1<<i)*n+i]=1;for(let s=1;s<1<<n;s++)for(let i=0;i<n;i++)if(a[s*n+i]){let U=A[i]&~s;while(U){let v=U&-U,j=31-Math.clz32(v);a[(s|v)*n+j]+=a[s*n+i];U^=v}}return a.slice(-n).reduce((p,q)=>p+q,0)}
 function sk(A,v){let c=Array(n+1).fill(0),edge=(i,j)=>A[i]>>j&1;for(let p of P[v]){let req=0,opt=edge(v,p[0])+edge(p.at(-1),v),ok=true;for(let j=0;j<p.length-1;j++){let u=p[j],w=p[j+1],b=edge(u,v)&&edge(v,w);
 if(!edge(u,w)){if(!b){ok=false;break}req++;}else if(b)opt++;
 }if(ok)for(let j=0;j<=opt;j++)c[req+j]+=C[opt][j];
 }return c; }
 return {ps,arcs,H,sk};
}

"use strict";
const {arcs,sk}=setup(6);
const expected=[[0,43,45,12,0,0,0],[0,45,45,12,0,0,0]];
// Coefficient zero is irrelevant, because the substituted module is nonempty.
for(const [z,a] of [344,1368].entries()){
 let [A]=arcs(a),v=sk(A,1);v[0]=0;
 if(String(v)!==String(expected[z]))throw Error("skeleton");
}
function expand(mask,r,cyclic){
 let [base]=arcs(mask),n=r+5,orig=[0,...Array(r).fill(1),2,3,4,5],A=Array(n).fill(0),d=Array(n).fill(0);
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(i!==j){
  let yes=orig[i]!==orig[j]?(base[orig[i]]>>orig[j]&1):cyclic?((j-i+r)%r===1):i<j;
  if(yes){A[i]|=1<<j;d[i]++}
 }
 return [A,d];
}
function h(A){let n=A.length,lim=1<<n,F=new Float64Array(lim*n);for(let v=0;v<n;v++)F[(1<<v)*n+v]=1;
 for(let s=1;s<lim;s++)for(let i=0;i<n;i++)if(F[s*n+i])for(let u=A[i]&~s;u;u&=u-1){let b=u&-u,j=31-Math.clz32(b);F[(s|b)*n+j]+=F[s*n+i]}
 return F.slice(-n).reduce((a,b)=>a+b,0);
}
function strong(A){let n=A.length;for(let i=0;i<n;i++){let p=1<<i;for(let t=0;t<n;t++)for(let v=0;v<n;v++)if(p>>v&1)p|=A[v];if(p!==(1<<n)-1)return false;}return true;}
let rows=[];
for(let r=1;r<=8;r++){
 let [A,a]=expand(344,r,false),[B,b]=expand(1368,r,false);
 [b[r+1],b[r+3]]=[b[r+3],b[r+1]];
 if(String(a)!==String(b)||!strong(A)||!strong(B))throw Error("score or strong");
 const C=h(A),D=h(B);if(C!==12*3**r+9*2**r-11||D!==C+2)throw Error("Hamilton");
 rows.push([r+5,C,D]);
}
const X=h(expand(344,3,true)[0]),Y=h(expand(1368,3,true)[0]);
if(Y-X!==6)throw Error("module gain");
console.log({rows,triangleModule:[X,Y]});
