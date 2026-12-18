
'use strict';
for(const p of [3,5,7,11]){
const m=n=>((n%p)+p)%p;
const P0=(x,n)=>{let a=1;while(n){if(n%2)a=a*x%p;x=x*x%p;n=Math.floor(n/2);}return a;};
let N=2;while(P0(N,(p-1)/2)!==p-1)N++;
const add=(x,y)=>m(x%p+y%p)+p*m((x/p|0)+(y/p|0));
const neg=x=>m(-(x%p))+p*m(-(x/p|0));
const mul=(x,y)=>{let a=x%p,b=x/p|0,c=y%p,d=y/p|0;return m(a*c+N*b*d)+p*m(a*d+b*c)};
const pow=(x,n)=>{if(!x)return n===0?1:0;n%=p*p-1;let a=1;while(n){if(n%2)a=mul(a,x);x=mul(x,x);n=Math.floor(n/2);}return a;};
function rows(V,r){
 const D=[Array.from({length:r+1},(_,k)=>+(k===1))];
 for(let n=1;n<=r+1;n++){
  const W=Array(r+1).fill(0);
  for(let i=0;i<n;i++){
   let A=[1,...Array(r).fill(0)];
   for(let j=1;j<=r;j++){
    A=Array.from({length:r+1},(_,k)=>{let v=0;for(let l=1;l<=k;l++)v=add(v,mul(A[k-l],D[i][l]));return v;});
    const c=mul(m((j%2?-1:1)*P0(j,p-2)),pow(V[i],p**(n-i)-j));
    for(let k=j;k<=r;k++)W[k]=add(W[k],mul(c,A[k]));
   }
  }
  D.push(W);
 }
 return D;
}
function det(A){let res=1;for(let j=0;j<A.length;j++){let i=j;while(i<A.length&&!A[i][j])i++;if(i===A.length)return 0;if(i!==j){[A[i],A[j]]=[A[j],A[i]];res=neg(res);}let z=A[j][j];res=mul(res,z);const u=pow(z,p*p-2);for(let l=j+1;l<A.length;l++){const c=mul(A[l][j],u);for(let k=j;k<A.length;k++)A[l][k]=add(A[l][k],neg(mul(c,A[j][k])));}}return res;}
const V=[1], cert=[];
for(let r=1;r<p;r++){
 let found=false;
 for(let v=1;v<p*p;v++){
   V[r]=v;
   const D=rows(V,r);const value=det(D.slice(2).map(x=>x.slice(1)));
   if(value&&D[r+1][1]){cert.push({r,value});found=true;break;}
 }
 if(!found)throw Error(JSON.stringify({p,r,V}));
}
console.log(JSON.stringify({p,nonresidue:N,V,cert}));
}
