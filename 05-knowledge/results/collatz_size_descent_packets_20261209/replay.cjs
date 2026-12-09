'use strict';
const eq=(a,b)=>{if(String(a)!==String(b))throw Error(String(a)+' != '+String(b));};
const ok=(x,m='certificate')=>{if(!x)throw Error(m);};
const range=n=>Array.from({length:n},(_,i)=>i),pop=a=>a.toString(2).replace(/0/g,'').length;
const T=n=>n%2n?(3n*n+1n)/2n:n/2n;
function tape(n,k){
 let b=0n,d=1n,M=1n,v=n,w='';
 for(let i=0;i<k;i++){if(v%2n){b=3n*b+M;d*=3n;w+='1';}else w+='0';M*=2n;v=T(v);}
 return {w,d,M,b,v};
}
function restore(k,s,b){
 let w=Array(k).fill(0),next=0;for(let i=0;i<s;i++){
  let j=0,t=b;ok(t>0n);while(t%2n===0n)t/=2n,j++;
  ok(j>=next&&j<k);next=j+1;w[j]=1;b-=2n**BigInt(j)*3n**BigInt(s-i-1);
 }eq(b,0n);return w.join('');
}
for(let k=1;k<=9;k++){
 const N=2**k,m=new Set();
 for(let r=0;r<N;r++){
  let n=BigInt(N+r), a=tape(n,k), c=tape(n+a.M,k);
  eq(a.w,c.w);eq(c.v-a.v,a.d);eq(a.M*a.v,a.d*n+a.b);m.add(a.w);
  eq(restore(k,pop(parseInt(a.w,2)),a.b),a.w);
  const z=tape(a.v,3),combined=tape(n,k+3);
  eq(combined.b,z.d*a.b+a.M*z.b);
  eq(combined.d,a.d*z.d);
  if(a.d<a.M){
   const prev=tape(n,k-1); if(!range(k).some(i=>{let p=tape(n,i);return p.d<p.M;})){
    ok(3n*a.b<=BigInt(pop(parseInt(a.w,2)))*a.d);
    if((a.M-a.d)*n>a.b)ok(a.v<n&&prev.v>=n);
   }
  }
 }eq(m.size,N);
}
for(let a=1;a<=8;a++){
 const j=3**(a-1),m=(2n**BigInt(j)+1n)/3n**BigInt(a),n=2n**BigInt(a)*m-1n, x=tape(n,a);
 eq(x.w,'1'.repeat(a));eq(x.v,2n**BigInt(j));eq(tape(x.v,j).v,1n);
}
const chain=[[27,59,23],[23,5,20],[20,1,10],[10,1,5],[5,2,4],[4,1,2],[2,1,1]];
for(const [a,k,b] of chain){
 let n=BigInt(a),p=n;for(let j=0;j<k;j++){ok(p>=n);p=T(p);}eq(p,b);
}
function profile(A){
 const n=A.length,M=1<<n,H=new Int32Array(M),D=new Int32Array(M*n);H[0]=1;
 for(let s=1;s<M;s++)for(let i=0;i<n;i++)if(s>>i&1){
  let t=s^(1<<i),v=0;if(t===0)v=1;else for(let z=t&A[i];z;z&=z-1)v+=D[t*n+31-Math.clz32(z&-z)];
  D[s*n+i]=v;H[s]+=v;
 }
 const W=new Int32Array(M);for(let s=0;s<M;s++)for(let a=s;;a=(a-1)&s){W[s]+=H[a]*H[s^a];if(!a)break;}
 return [H[M-1],W[M-1],H.reduce((p,x,i)=>p+x*W[(M-1)^i],0)];
}
function iso(A,B){
 const n=A.length,da=A.map(pop),db=B.map(pop),q=[];
 function go(U){if(!U)return true;
 const i=q.length;for(let z=U;z;z&=z-1){let j=31-Math.clz32(z&-z);
  if(da[i]===db[j]&&q.every((v,k)=>(A[i]>>k&1)===(B[j]>>v&1))){
   q.push(j);if(go(U^(1<<j)))return true;q.pop();
  }
 }return false;}
 return go((1<<n)-1);
}
const atoms=[[50,12,9,17,38,78,31],[34,28,9,17,37,78,31],[50,28,9,17,36,78,31],[18,76,9,17,38,79,29],[38,92,8,17,37,78,29],[14,100,8,18,39,77,29],[26,108,9,16,38,77,29],[14,116,8,18,37,77,29],[34,20,25,19,33,78,31],[34,60,25,17,33,76,31],[10,108,25,16,35,77,29],[2,68,57,19,35,75,29]],v32=[16,9,27,22,14,2,23,26,10,15,1,8,28,21,4,32,17,19,30,6,3,13,12,24,25,11,5,31,18,7,29,20],v38=[18,31,33,16,9,27,37,12,24,25,11,38,26,10,15,21,28,36,13,23,2,34,30,19,6,3,22,14,35,1,8,17,32,4,5,20,29,7];

for(let j=0;j<atoms.length;j++){
 let a=atoms[j];eq(profile(a),[89,1240,8595]);
 for(let i=0;i<7;i++)eq(a[i]>>((i+1)%7)&1,1);
 for(let i=0;i<j;i++)ok(!iso(atoms[i],a));
}
eq(atoms[0].map((x,i)=>x^atoms[2][i]),[0,16,0,0,2,0,0]);
eq(atoms[1].map((x,i)=>x^atoms[2][i]),[16,0,0,0,1,0,0]);
eq(profile([34,12,9,17,39,78,31]).slice(0,2),[83,1144]);
function cycles(A){
 const n=A.length,l=Array(n+1).fill(0),tri=[];for(let v=0;v<n;v++){
  function go(w,U,k){if(k>=3&&A[w]>>v&1){l[k]++;if(k===3)tri.push(U);}for(let u=v+1;u<n;u++)if(!(U>>u&1)&&(A[w]>>u&1))go(u,U|(1<<u),k+1);}
  go(v,1<<v,1);
 }
 let d=0;for(let i=0;i<tri.length;i++)for(let j=0;j<i;j++)if(!(tri[i]&tri[j]))d++;
 return [l[5],d];
}
eq(atoms.slice(0,3).map(cycles).flat(),[16,6,20,4,20,4]);
for(const ring of [v32,v38]){
 const n=ring.length;eq([...ring].sort((a,b)=>a-b),range(n).map(i=>i+1));
 for(let i=0;i<n;i++)ok(Number.isInteger(Math.sqrt(ring[i]+ring[(i+1)%n])));
}
function formula(m,t){return 89n**BigInt(m)+(1240n**BigInt(m)<<BigInt(t));}
function prime(n){if(n<2n)return false;if(n%2n===0n)return n===2n;if(n%3n===0n)return n===3n;
 for(let d=5n;d*d<=n;d+=6n)if(n%d===0n||n%(d+2n)===0n)return false;
 return true;}
eq(formula(1,23),10401874009n);eq(formula(4,8),605238785302241n);
ok(prime(formula(1,23)));ok(prime(formula(4,8)));
function host(digits,t){
 const N=7*digits.length+t+2,B=N-2,Z=N-1;
 const block=v=>v<t?-1:Math.floor((v-t)/7);
 return range(N).map(i=>range(N).reduce((s,j)=>{
  if(i===j)return s;
  let a=i===B?j===Z:i===Z?j<B:j===B?true:j===Z?false:
    i<t||j<t||block(i)!==block(j)?i<j:Boolean(atoms[digits[block(i)]][(i-t)%7]>>((j-t)%7)&1);
  return s|(a?1n<<BigInt(j):0n);
 },0n));
}
for(let [digits,t] of [[[0],0],[[11],1]]){
 const a=host(digits,t);eq(profile(a.map(Number))[0],formula(1,t));
}
let order38=host([2,3,4,11],8), N=order38.length;
eq(N,38);eq(order38.map((r,j)=>r.toString(2).replace(/0/g,'').length===1?j:-1).filter(i=>i>=0),[36]);
eq(order38[36],1n<<37n);
for(let i=0;i<N;i++)eq((order38[i]>>BigInt((i+1)%N))&1n,1n);
const dig=[2,3,4,11];eq([12*dig[0]+dig[1],12*dig[2]+dig[3]],[27,59]);

function attachRing(rows,v){
 const n=v.length,R=Array(n).fill(0n);
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(rows[i]>>BigInt(j)&1n)R[v[i]-1]|=1n<<BigInt(v[j]-1);
 return R;
}
function decodeHost(A){
 const n=A.length, V=range(n), b=V.find(i=>pop(A[i])===1);
 ok(b!==undefined&&V.filter(i=>pop(A[i])===1).length===1);
 const z=V.find(i=>A[b]>>BigInt(i)&1n), U=V.filter(i=>i!==b&&i!==z), bit=i=>1n<<BigInt(i);
 const mask=U.reduce((a,i)=>a|bit(i),0n),r=new Map();
 for(let i of U){
  let active=bit(i),current;
  do{current=active;for(let j of U)if(active&bit(j))active|=A[j]&mask;}while(active!==current);
  r.set(i,active);
 }
 const unseen=new Set(U),groups=[];
 for(let i of U)if(unseen.has(i)){
  let C=U.filter(j=>(r.get(i)&bit(j))&&(r.get(j)&bit(i)));C.forEach(j=>unseen.delete(j));groups.push(C);
 }
 groups.sort((X,Y)=>A[X[0]]&bit(Y[0])?-1:1);
 const ds=[];let t=0;
 for(const X of groups){
  if(X.length===1){ok(ds.length===0);t++;continue;}
  eq(X.length,7);
  const C=X.map(i=>X.reduce((s,j,k)=>s|((A[i]>>BigInt(j)&1n)?1<<k:0),0));
  const d=atoms.findIndex(R=>iso(R,C));ok(d>=0);ds.push(d);
 }
 return [t,ds];
}
const worked=chain.map(([n,k,m])=>{
 const digits=[Math.floor(n/12),n%12,Math.floor(k/12),k%12];
 const R=attachRing(host(digits,8),v38),[t,d]=decodeHost(R);
 eq(t,8);eq(d,digits);
 const root=d[0]*12+d[1], depth=d[2]*12+d[3];
 eq([root,depth],[n,k]);eq(tape(BigInt(root),depth).v,m);
 return R.map(String);
});
console.log('Collatz packets, exact return counts, prime certificates, and explicit square-sum transports passed.');
