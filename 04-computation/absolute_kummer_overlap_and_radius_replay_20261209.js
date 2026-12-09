'use strict';
function ok(x){if(!x)throw Error("certificate failed");}
function mod(x,m){return (x%m+m)%m;}
function egcd(a,b){if(!b)return [a,1n,0n];const [d,u,v]=egcd(b,a%b);return [d,v,u-(a/b)*v];}
function inv(a,m){const [d,u]=egcd(mod(a,m),m);ok(d===1n);return mod(u,m);}
function phi(p,i){return i===0?1:(p-1)*p**(i-1);}
function ghost(p,r){
 const D=p**r,ret=[];
 for(let i=0;i<=r;i++){
   const n=phi(p,i),coeff=Array(n).fill(0n);
   if(i===0) coeff[0]=-1n;else for(let j=0;j<p-1;j++) coeff[j*p**(i-1)]=1n;
   const M=Array.from({length:n},()=>Array(D).fill(0n));let v=Array(n).fill(0n);v[0]=1n;
   for(let j=0;j<D;j++){
     v.forEach((t,k)=>M[k][j]=t);
     const a=v.at(-1);
     v=v.map((x,k)=>(k?v[k-1]:0n)-a*coeff[k]);
   }
   ret.push(...M);
 }
 return ret;
}
function pSmith(M,p,K){
 let f=BigInt(p),m=f**BigInt(K),A=M.map(r=>r.map(x=>mod(x,m))),out=[];
 for(let j=0;j<K;j++){
  let k=0;
  while(k<A.length){
   let i=k,b=-1;
   for(;i<A.length;i++){b=A[i].findIndex((x,l)=>l>=k&&x%f!==0n);if(b>=0)break;}
   if(b<0)break;
   [A[i],A[k]]=[A[k],A[i]];
   for(let z=0;z<A.length;z++)[A[z][b],A[z][k]]=[A[z][k],A[z][b]];
   const g=inv(A[k][k],m);
   for(let z=k+1;z<A.length;z++){
     const u=mod(A[z][k]*g,m);
     for(let l=k;l<A.length;l++)A[z][l]=mod(A[z][l]-u*A[k][l],m);
   }
   k++;
  }
  out.push(k);
  A=A.slice(k).map(r=>r.slice(k).map(x=>{ok(x%f===0n);return x/f;}));m/=f;
  if(!A.length)break;
 }
 ok(!A.length);
 return out;
}
const smith=[];
for(const [p,r] of [[2,1],[2,2],[2,3],[2,5],[3,1],[3,2],[3,3],[3,4],[5,1],[5,2],[7,2]]){
 const A=ghost(p,r), val=pSmith(A,p,r+1);
 ok(val.join()===Array.from({length:r+1},(_,i)=>phi(p,r-i)).join());
 const indexExponent=val.reduce((s,x,i)=>s+x*i,0);ok(indexExponent===(p**r-1)/(p-1));
 smith.push({p,r,val,indexExponent});
}
const fronts=[];
function vp(n,p){let i=0;while(n%p===0){i++;n/=p;}return i;}
for(const p of [2,3,5,7])for(const r of [1,2,3]){
 const n=p**r;
 for(let j=0;j<r;j++){
   const den=p**j*(p-1),h=[];
   for(let k=1;k<=n;k++)h.push((r-vp(k,p))*den+k);
   let s=Math.min(...h),F=h.flatMap((x,i)=>x===s?[i+1]:[]);
   ok(F.join()===[p**j,p**(j+1)].join());
   if(r===3)fronts.push({p,r,den,F});
 }
}
const layer=[];
for(const [a,b] of [[6,10],[2,2],[21,35],[63,105],[27,81]]){
 const [d,u,v]=egcd(BigInt(a),BigInt(b));
 const A=BigInt(a)/d,B=BigInt(b)/d;
 ok(A*u+B*v===1n);
 // Exponent rows (A,-B) for z; (v,u) for t.
 ok(A*u+B*v===1n);
 for(const p of [2,3,5,7]) {
   const da=egcd(BigInt(p*a),BigInt(b))[0],db=egcd(BigInt(a),BigInt(p*b))[0];
   ok(da>=d&&db>=d);
 }
 layer.push([a,b,String(d),u.toString(),v.toString()]);
}
const answer={smith,fronts,layer};
if(typeof console!=="undefined")console.log(JSON.stringify(answer,null,2));
