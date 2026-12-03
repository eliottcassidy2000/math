const assert=require("node:assert/strict");
const data=[[17,[13,3,1],[3,3,11],[15,1,1],[1,1,1,1,1,2,2]],[35,[34,1],[3,3,29],[28,6,1],[1,1,1,1,2,2,3]],[55,[55],[3,5,47],[55],[1,1,1,1,1,2,4]],[61,[55,5,1],[3,5,53],[55,6],[1,1,1,1,3,3,3]],[73,[55,13,5],[3,3,67],[45,28],[1,1,1,1,2,3,4]],[79,[55,21,3],[3,3,73],[78,1],[1,1,1,3,3,3,3]],[80,[55,21,3,1],[7,73],[78,1,1],[2,2,2,2,2,2,4]],[200,[144,55,1],[3,197],[190,10],[1,1,1,1,2,4,6]],[206,[144,55,5,2],[7,199],[190,15,1],[1,1,1,3,3,3,6]],[213,[144,55,13,1],[3,11,199],[210,3],[1,1,1,1,3,4,6]],[225,[144,55,21,5],[3,11,211],[210,15],[1,1,2,4,4,4,5]],[309,[233,55,21],[3,13,293],[231,78],[1,1,3,3,3,3,7]]];

const emit=(x)=>console.log(JSON.stringify(x));
const L=1024n, K=[2913n,2459n,1897n,1071n], E=[17,35,55,61,73,79,80,200,206,213,225,309];
const O=x=>(2n*x**3n+x)/3n;
const tri=x=>x*(x+1n)/2n;
function fam(e,x){
 const j=Number(((1n-e)%4n+4n)%4n), D=2n*e+1n;
 const p=(L*x)**2n+D;
 if(x%2n!==1n||p%3n===0n)return null;
 const a=(K[j]*x*p+L*x+1n)/2n;
 const B=BigInt(j)*((p**3n+5n*p)/6n)+BigInt(3-j)*2n*O(p);
 const H=2n*a*(a-1n)+1n+e;
 if((H-B)%(4n*p)!==0n)throw Error("congruence");
 return {j,p,a,R:(H-B)/(4n*p),H,B};
}
for(const e0 of E){
 const e=BigInt(e0);
 for(let x=1n;x<96n;x+=2n){const f=fam(e,x);
 if(!f||(f.j===0&&f.R%8n!==1n))continue;
 if(!(32n*(f.H-f.B)>f.p**3n&&16n*(f.H-f.B)<f.p**3n))throw Error("window");
 emit(Object.entries({e,x,j:f.j,p:f.p,a:f.a,R:f.R}).map(([k,v])=>[k,String(v)]));break;}
}
const e=79n,{p,a,R}=fam(e,1n);
const z=Number(4n*R+1n);let sol=[];
outer:for(let u=1;u*u<=z;u+=2)for(let v=0;u*u+v*v<=z;v+=2){const w=Math.sqrt(z-u*u-v*v);if(Number.isInteger(w)&&w%2===0){sol=[u,v,w];break outer;}}
const [u,v,w]=sol, b=BigInt((u+v-1)/2), b1=BigInt(Math.abs((u-v-1)/2+.5)-.5), c=BigInt(w/2);
const m=(p-1n)/2n;
const inds=[a-1n,m-b,m+1n+b,m-b1,m+1n+b1,p-c,p+c];
const N=O(a)+e; if(inds.reduce((s,i)=>s+O(i),0n)!==N||inds.some(v=>v<1n))throw Error("sum");
emit({sol,R:String(R),inds:inds.map(String),N:String(N),b:[b,b1,c].map(String)});

const cost=[0],sum=a=>a.reduce((s,i)=>s+i,0), prime=p=>p>=2&&!Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(q=>p%q===0);
for(let n=1;n<=309;n++){
 cost[n]=1e6;
 for(let i=1;O(BigInt(i))<=n;i++)cost[n]=Math.min(cost[n],1+cost[n-Number(O(BigInt(i)))]);
}
const F=[1,2];while(F.at(-1)<309)F.push(F.at(-1)+F.at(-2));
for(const [e,z,g,t,indices] of data){
 assert.equal(sum(z),e); assert.equal(sum(g),e); assert.equal(sum(t),e);
 assert.ok(g.every(prime)&&t.every(h=>Number.isInteger(Math.sqrt(8*h+1))));
 assert.ok(z.every((v,i)=>F.includes(v)&&(i===0||F.indexOf(z[i-1])-F.indexOf(v)>1)));
 assert.equal(indices.reduce((a,i)=>a+O(BigInt(i)),0n),BigInt(e));
 assert.equal(cost[e],7);
}
assert.deepEqual([...Array(310).keys()].filter(i=>cost[i]===7),E);
for(let j=0n;j<4n;j++){
 const q=6n*L*L, diff=3n*K[j]**2n-(24n-7n*j)*L*L;
 assert.ok(1000n*diff>46n*q && 1000n*diff<50n*q);
}
for(let e=0n;e<=1000n;e++){
 let count=0,period=[];
 for(let x=1n;x<96n;x+=2n){
   const r=fam(e,x);
   if(!r||(r.j===0&&r.R%8n!==1n))continue;
   count++;period.push(x);
 }
 assert.ok(count);
 for(const x0 of period) for(const block of [1n,3n,101n]){
   const f=fam(e,x0+96n*block);
   assert.ok(f&&(f.j!==0||f.R%8n===1n));
   assert.ok(32n*(f.H-f.B)>f.p**3n&&16n*(f.H-f.B)<f.p**3n);
 }
}
console.log("Exact table, constants, and first 1001 residual rails checked");
