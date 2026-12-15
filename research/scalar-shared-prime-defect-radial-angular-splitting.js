'use strict';
console.log((()=>{
function run(p,n){
 const V=[];for(let x=1;x<p**n;x++){let v=[],z=x;for(let i=0;i<n;i++){v.push(z%p);z=z/p|0}if(v.find(y=>y)!==1)continue;V.push(v)}
 const t=Array.from({length:(p+1)/2},(_,i)=>i),marks=[[0,[],0],[1,[],1],...V.flatMap(v=>t.map(x=>[2,v,x]))];
 const dot=(u,v)=>u.reduce((s,x,i)=>s+x*v[i],0),R=r=>r%p===0?p-1:-1;
 const val=(a,b)=>{const [j,v,x]=a,[k,w,y]=b;if(j===0)return 1;if(k===0)return x&&j===2?2*(p-1):p-1;if(j===1)return R(y);
  const z=k===1?0:dot(v,w);return x?R(z+x*y)+R(z-x*y):R(z)};
 const P=BigInt(p),Q=P**20n,mod=z=>(z%Q+Q)%Q;
 const A=marks.map(a=>marks.map((b,i)=>BigInt(i?(val(a,b)-val(a,marks[0]))/p:val(a,b))).map(mod));
 function order(x){if(x===0n)return 20;let i=0;while(x%P===0n){x/=P;i++}return i}
 function inv(x){let a=x,b=Q,u=1n,v=0n;while(b){let d=a/b;[a,b]=[b,a%b];[u,v]=[v,u-d*v]}return mod(u)}
 let data=[];
 for(let i=0;i<A.length;i++){
  let w=20,b,c;for(let j=i;j<A.length;j++)for(let k=i;k<A.length;k++){let o=order(A[j][k]);if(o<w){w=o;b=j;c=k}}
  if(w===20)throw Error("precision");
  [A[i],A[b]]=[A[b],A[i]];for(let j=0;j<A.length;j++)[A[j][i],A[j][c]]=[A[j][c],A[j][i]];
  let d=P**BigInt(w),z=inv(A[i][i]/d);for(let k=i;k<A.length;k++)A[i][k]=mod(A[i][k]*z);
  for(let j=i+1;j<A.length;j++){const z=A[j][i]/d;for(let k=i;k<A.length;k++)A[j][k]=mod(A[j][k]-z*A[i][k])}if(w)data.push(w);
 }
 let coeff=[1];for(let i=0;i<n;i++){let b=Array(coeff.length+p-1).fill(0);for(let d=0;d<coeff.length;d++)for(let j=0;j<p;j++)b[d+j]+=coeff[d];coeff=b}
 let want=[];for(let a=1;a<=n;a++){
  let d=a*(p-1),m=(coeff[d]??0)+(coeff[d+p-1]??0);for(let j=2;j<=p-3;j+=2)m+=coeff[d+j]??0;
  for(let i=0;i<m;i++)want.push(a);
 }
 if(data.join()!==want.join())throw Error(JSON.stringify({p,n,data,want}));
 return {p,n,marks:marks.length,data};
}
return [[3,1],[3,2],[3,3],[3,4],[5,1],[5,2],[5,3],[7,1],[7,2],[11,2]].map(([p,n])=>run(p,n));

})());
