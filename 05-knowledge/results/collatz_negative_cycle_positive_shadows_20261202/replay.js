'use strict';

const mod=(x,m)=>(x%m+m)%m;
function U(x,e){return x%2?(3*x+e)/2:x/2;}
function tr(x,e,m,k){
 const r=[mod(x,m)],w=[];
 for(let i=0;i<k;i++){w.push(mod(x,2));x=U(x,e);r.push(mod(x,m));}
 return [r.join(','),w.join('')];
}
function ell(m){
 const e=1,inv=(m+1)/2,r=mod(-e*inv,m),q=[r],at=new Int32Array(m);
 at.fill(-1);at[r]=0;
 for(let i=0;i<q.length;i++){
  const a=q[i];for(const y of [a*inv,(3*a+e)*inv]){
   const b=mod(y,m);if(b===r)return at[a]+1;
   if(at[b]<0){at[b]=at[a]+1;q.push(b);}
  }
 }
 throw Error('no return');
}

const ok=(x,m)=>{if(!x)throw Error(m);};
function stationary(a){
 let v=[1n],den=1n;
 for(let b=1;b<=a;b++){
  const N=3**b,L=2*3**(b-1),z=Array(N).fill(0n);
  let p=2;
  for(let j=1;j<=L;j++){
   const w=1n<<BigInt(L-j);
   for(let r=0;r<N;r++){
    const t=p*r%N;
    if(t%3===1)z[r]+=w*v[(t-1)/3];
   }
   p=p*2%N;
  }
  v=z;den*=(1n<<BigInt(L))-1n;
 }
 return [v,den];
}
const g=(x,y)=>y?g(y,x%y):x;
const masses=[];
for(let a=1;a<=6;a++){
 const m=3**a,[v,d]=stationary(a),r=(m-1)/2;
 ok(v.reduce((x,y)=>x+y,0n)===d,'probability normalizes');
 let w=Array(m).fill(0n);
 for(let x=0;x<m;x++){const h=(m+1)/2;w[x*h%m]+=v[x];w[(3*x+1)*h%m]+=v[x];}
 ok(w.every((x,i)=>x===2n*v[i]),'stationary integer equation');
 const b=v[r],j=g(b,d);masses.push([String(b/j),String(d/j)]);
 ok(b*3n*(1n<<BigInt(a-1))>=d&&b*3n*7n**BigInt(a-1)<=d*4n**BigInt(a-1),'exact exponential bounds');
}
ok(JSON.stringify(masses.slice(0,3))==='[["1","3"],["11","63"],["23285","262143"]]','small exact masses');
let prob=Array(27).fill(1/27),sum=0;
for(let n=0;n<100;n++){
 sum+=prob[13];const next=Array(27).fill(0);for(let i=0;i<27;i++){next[i*14%27]+=prob[i]/2;next[(3*i+1)*14%27]+=prob[i]/2;}prob=next;
}
ok(sum>8.698&&sum<8.700,'finite-start cost');
for(const [x,l,c] of [[-1,1,1],[-5,3,2],[-17,11,7]]){
 let y=x,odd=0;for(let i=0;i<l;i++){odd+=mod(y,2);y=U(y,1);if(i+1<l)ok(y!==x,'primitive cycle');}
 ok(y===x&&odd===c,'cycle word');
 for(let q=1;q<=5;q++)for(let t=1;t<=60;t++){
  const X=BigInt(x)+BigInt(t)*(1n<<BigInt(q*l));let Y=X;
  for(let i=0;i<q*l;i++)Y=Y&1n?(3n*Y+1n)/2n:Y/2n;
  ok(Y>0n&&Y-BigInt(x)===3n**BigInt(q*c)*BigInt(t),'exact affine cylinder');
 }
}
console.log(JSON.stringify({masses,sum}));
