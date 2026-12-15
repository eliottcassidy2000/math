// Node.js, with no third-party dependencies.
function replay(){
const N=1200000, mark=new Uint8Array(N),P=[];
for(let i=2;i<N;i++)if(!mark[i]){if(i>2)P.push(i);for(let j=i*i;j<N;j+=i)mark[j]=1;}
const a=P.slice(1).map((p,i)=>(p-P[i])/2),gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const s=(t,i)=>{let lo=a[i],hi=lo,g=0,b=0;for(let j=0;j<=t;j++){let v=a[i+j];lo=Math.min(lo,v);hi=Math.max(hi,v);g=gcd(g,v-a[i]);if((j&t)===j)b^=v;}return[g&&((b&(g&-g))?g:0),2*g,hi-lo];};
const ok=([r,m,h],v)=>v<=h&&(m?(v-r)%m===0:v===r);
const vals=([r,m,h])=>m?Array.from({length:1+Math.floor((h-r)/m)},(_,j)=>r+j*m):[r];
const zeroOnly=([r,m,h])=>!r&&(!m||h<m);
const trueAt=(t,i)=>{let x=a.slice(i,i+t+1);while(x.length>1)x=x.slice(1).map((v,j)=>Math.abs(v-x[j]));return x[0];};
function assert(ok,where){if(!ok)throw Error(JSON.stringify(where));}
function fixture(start,d,X,actual){
 const i=P.indexOf(start),[A,B]=[s(2,i+1),s(2,i+2)];
 const M=[0,1,2].map(j=>s(3,i+j)),L=s(4,i),R=s(4,i+1),F=s(5,i);
 assert(zeroOnly(s(2,i))&&zeroOnly(s(2,i+3))&&ok(M[1],d),start);
 let pairs=[],Z=new Set();
 for(let x of vals(A))for(let y of vals(B))if(Math.abs(x-y)===d){
   const l=Math.abs(x-d),r=Math.abs(y-d),z=Math.abs(l-r);
   if(ok(M[0],x)&&ok(M[2],y)&&ok(L,l)&&ok(R,r)&&ok(F,z)){pairs.push([x,y]);Z.add(z);}
 }
 assert(Z.size===1&&Z.has(d),{start,Z:[...Z]});
 for(const u of X)assert(pairs.some(([x,y])=>x===u&&y===u+d),[start,u]);
 for(const x of X)for(const y of X)if(x!==y){
   let z=Math.abs(Math.abs(x-d)-y);assert(ok(F,z)&&!Z.has(z),[start,d,x,y,z]);
 }
 const got=Math.abs(trueAt(2,i+1)-trueAt(2,i+2));assert(got===actual,[start,got,actual]);
 return {primeWindow:P.slice(i,i+7),candidateD:d,actualD:got,requiredDistinctKeys:X.length};
}
const fixtures=[
 fixture(767147,1,[2,6,10,14],1),
 fixture(861437,1,[3,7,11,15,19],7),
 fixture(1164689,0,[1,3,5,7,9,11,13,15,17],10)
];
// Compare exact affine pullbacks (via direct integer filtering of each AP,
// so this test shares no generalized CRT implementation) to brute x,y.
let rng=8173;
const rand=n=>{rng=(Math.imul(rng,1664525)+1013904223)>>>0;return rng%n;};
for(let it=0;it<8000;it++){
 const randomAP=()=>{let m=1+rand(4),h=8+rand(25);return [rand(m),m,h];};
 let A=randomAP(),B=randomAP(),M0=randomAP(),M1=randomAP(),M2=randomAP(),L=randomAP(),R=randomAP(),F=randomAP();
 let d=rand(20),brute=new Set(),reduced=new Set();
 for(let x of vals(A))for(let y of vals(B))if(Math.abs(x-y)===d&&ok(M1,d)){
  const l=Math.abs(x-d),r=Math.abs(y-d),z=Math.abs(l-r);
  if(ok(M0,x)&&ok(M2,y)&&ok(L,l)&&ok(R,r)&&ok(F,z))brute.add(z);
 }
 if(ok(M1,d))for(let swap=0;swap<2;swap++)for(let branch=0;branch<3;branch++){
   for(let u=0;u<=Math.max(A[2],B[2]);u++){
    if(branch===0&&!(2*u<=d)||branch===1&&!(2*u>d&&u<d)||branch===2&&!(u>=d&&2*u>d))continue;
    const x=swap?u+d:u,y=swap?u:u+d;
    const small=branch===2?u-d:d-u,l=swap?u:small,r=swap?small:u;
    const z=branch===0?d-2*u:branch===1?2*u-d:d;
    if(ok(A,x)&&ok(B,y)&&ok(M0,x)&&ok(M2,y)&&ok(L,l)&&ok(R,r)&&ok(F,z))reduced.add(z);
   }
 }
 assert(brute.size===reduced.size&&[...brute].every(z=>reduced.has(z)),{it,d,brute:[...brute],reduced:[...reduced]});
}
return {fixtures,affinePullbackComparisons:8000};

}
console.log(JSON.stringify(replay(),null,2));
