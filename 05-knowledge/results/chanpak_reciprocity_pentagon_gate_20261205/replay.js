// node replay.js
const assert=require('node:assert/strict');
function dp(n,arc){
 const T=1<<n,E=Array.from({length:T},()=>Array(n).fill(0)),H=Array(T).fill(0);H[0]=1;
 for(let i=0;i<n;i++)E[1<<i][i]=1;
 for(let s=1;s<T;s++)for(let i=0;i<n;i++)if(E[s][i]){
  const x=E[s][i];H[s]+=x;
  for(let j=0;j<n;j++)if(!(s>>j&1)&&arc(i,j))E[s|1<<j][j]+=x;
 }
 return {E,H}
}
function s(w,rev){
 const n=w.length,T=1<<n;
 const a=(i,j)=>i!==j&&(i===n?w[j]==='1':j===n?w[i]==='0':(i<j)!==rev.includes(''+Math.min(i,j)+Math.max(i,j)));
 const {E,H}=dp(n+1,a);let B=0;
 for(let i=1;i<T;i++)B+=H[T-1-i]*E[i].reduce((r,x,j)=>r+(w[j]==='0'?x:0),0);
 return [H[T-1],B,H[2*T-1]];
}
assert.deepEqual([0,1,2,3].map(b=>dp(4,(i,j)=>(i<j)!==Boolean((b&1)&&i+j===2||(b&2)&&i+j===4)).H[15]),[1,3,3,5]);
const w=x=>'010'+Array.from({length:5},(_,i)=>x>>i&1).join('')+'0';
const p=x=>s(w(x),['36','37','47']);
const center=s('111101000',['03','04','14']);
assert.deepEqual(center,[15,1701,1329]);
assert.deepEqual([7,14,19,26].map(p),[467,467,467,469].map(h=>[15,1371,h]));
let x=7;assert.deepEqual([3,0,4,2].map(i=>p(x^=1<<i)),[[15,1203,441],[15,1371,467],[15,1203,441],[15,1371,469]]);
function f(z){let p=0n,h=1n;for(const b of z.toString(2)){if(b==='0')h+=p+p%2n;p=2n*p+BigInt(b)}return h-z+z%2n}
function H(g,k,l,t){
 const m=(1n<<t)-1n,X=1n<<k,Y=1n<<l,L=t+8n;
 const z=g?10749245n:5788055n,u=m*(g?195n:105n),r=m*(g?189n:234n);
 return (g?1386n:1716n)*(z*(1n<<L)*X*Y+u*Y)+15n*(-z*r*X+f(z)+f(u)-2n)+(g?467n:1329n)
}
assert.equal(H(0,1n,1n,9n),5186624027756019n);
assert.equal(H(1,1n,1n,9n),7779936041634017n);
for(let i=1n;i<6n;i++)for(let j=1n;j<6n;j++)for(let k=9n;k<24n;k++)assert.equal(2n*H(1,i,j,k)-3n*H(0,i,j,k),-23n);
console.log('Four classes, exact suffix offsets, literal move route, and anchored fork replay passed.');
