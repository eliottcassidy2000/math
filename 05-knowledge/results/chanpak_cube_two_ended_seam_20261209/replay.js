// node replay.js

function test(x,msg){if(!x)throw Error(msg);}
function arcs(n,m) {
 let A=Array.from({length:n},()=>Array(n).fill(0)); let k=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
 A[i][j]=1-(m>>k++&1);A[j][i]=1-A[i][j];}
 return A;
}
function join(...bs){const V=bs.flatMap((B,i)=>B.map((_,j)=>[i,j]));
 return V.map(([i,j])=>V.map(([u,v])=>i===u?bs[i][j][v]:+(i<u)));
}
function apex(D,w){const n=D.length, cols=D.map((_,i)=>w>>i&1);
return D.map((r,i)=>r.concat(1-cols[i])).concat([cols.concat(0)]);}
function pad(A,a,right){return A.map((r,i)=>r.concat(+(right?(i!==a):(i===a))))
 .concat([A.map((_,i)=>+(right?(i===a):(i!==a))).concat(0)]);}
function count(A){
 const n=A.length, all=(1<<n)-1, f=Array.from({length:all+1},()=>new Float64Array(n));
 for(let s=1;s<=all;s++)for(let j=0;j<n;j++)if(s>>j&1){
  const t=s^(1<<j);if(!t){f[s][j]=1;continue;}
  let z=0;for(let i=0;i<n;i++)if(A[i][j])z+=f[t][i];f[s][j]=z;
 }
 return f[all].reduce((p,q)=>p+q,0);
}
const A=arcs(5,76), B=arcs(8,177769913);
test(count(A)===15&&count(B)===389,'core');
const as=[24,20],bs=[88,67];
for(const [D,ws,K,ops] of [[A,as,15,[41,43]],[B,bs,389,[1627,1629]]])
 test(ws.every((w,i)=>count(apex(D,w))===ops[i]),'apex');
for(let a=0;a<=3;a++)for(let b=0;b<=3;b++)for(let s=0;s<=1;s++){
 let T=apex(A,as[s]);
 for(let i=0;i<b;i++)T=pad(T,5,false);
 for(let i=0;i<a;i++)T=pad(T,5,true);
 const N=120*2**(a+b)-78*2**a-57*2**b+71+2*s-6*+(a===0)-9*+(b===0);
 test(count(T)===N,'exact endcaps');
}
for(let i=0;i<2;i++)for(let j=0;j<2;j++){
 const T=apex(join(A,B),as[i]|bs[j]<<5), T0=apex(join(A,B),as[0]|bs[0]<<5);
 test(count(T)-count(T0)===778*i+30*j,'independent coordinated repair');
}
for(let p=0;p<8;p++) for(let s=0;s<8;s++){
 const D=join(arcs(3,0),A,arcs(3,0));
 test(count(apex(D,p|(as[1]<<3)|(s<<8)))-count(apex(D,p|(as[0]<<3)|(s<<8)))===2,'arbitrary transitive tags');
}
console.log('32 endcap landings, four simultaneous settings, and 64 arbitrary-transitive-flank switches pass');
