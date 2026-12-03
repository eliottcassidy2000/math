const assert=require("node:assert/strict");
const T=x=>(x*x*x-x)/6;
const S=L=>L.reduce((s,x)=>s+T(x),0);
function rows(N,k=5,min=2){
 if(!k)return N===0?[[]]:[];
 const out=[];
 for(let v=min;k*T(v)<=N;v++)for(const tail of rows(N-T(v),k-1,v))out.push([v,...tail]);
 return out;
}
function pairings([a,b,c,d]){return [[a+b,c+d],[a+c,b+d],[a+d,b+c]];}
const src=rows(5988),dst=rows(5989);
assert.deepEqual([src.length,dst.length],[32,30]);
const cases=[];
for(const a of src)for(let i=0;i<5;i++){
 const s=a[i],b=a.filter((_,j)=>j!==i);
 if(b.every(v=>v===b[0]))continue;
 if(pairings(b).some(([u,v])=>u===v&&u%2===0)){
   const out=dst.filter(v=>v.includes(s));
   const sameS=rows(5989,5,1).filter(v=>v.includes(s)).filter(v=>v.reduce((t,x)=>t+x,0)===a.reduce((t,x)=>t+x,0));
   const key=JSON.stringify([a,s]);
   if(!cases.some(v=>v[0]===key))cases.push([key,out.length,sameS.length]);
 }
}
assert.deepEqual(cases,[[JSON.stringify([[3,5,13,21,29],3]),4,0],[JSON.stringify([[8,16,18,20,26],20]),4,0],[JSON.stringify([[12,12,17,24,24],17]),3,0]]);
for(const [a,b] of [[12,4],[9,1],[6,6]]){
 const wanted=[Math.min(a,b),Math.max(a,b)];
 const N=a*a+b*b;
 for(let u=0;u*u<=N;u++)for(let v=u;v*v+u*u<=N;v++)if(u*u+v*v===N)assert.deepEqual([u,v],wanted);
}
const first=[8,16,18,26,20],last=[13,14,21,24,20];
assert.deepEqual([S(first),S(last)],[5988,5989]);
for(let c=6;c<=100;c++){
 const v=c%2===0?1:0,u=(c+3-v)/2,w=u-1;
 const L=[c-u,c+u,c-v,c+v,20],R=[c-w,c+w,c,c+2,20];
 assert.ok(L.every(x=>x>=2)&&R.every(x=>x>=2));assert.equal(S(R)-S(L),1);
}
for(let V=5;V<=150;V+=10)if(V%3!==0){
 const c=(2*V*V+1)/3,M=(7*V*V+20)/15,u=(M+5)/2,U=(M-5)/2;
 const L=[c-u,c+u,c-1,c+1,20],R=[c-U,c+U,c+2-V,c+2+V,20];
 assert.ok(L.every(x=>x>=2)&&R.every(x=>x>=2));assert.equal(S(R)-S(L),1);
}
const n=45, A=Array.from({length:n},()=>Array(n).fill(0));
function put(a,b){A[a][b]=1;A[b][a]=0;}
for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)put(a,b);
for(let a=0;a<5;a++)for(let b=5;b<n;b++)put(b,a);
for(let a=9;a<13;a++)for(let b=5;b<9;b++)put(b,a);
const flips=[];
for(const [b,lose,gain] of [[5,1,0],[6,1,0],[7,3,2],[8,3,2]]){
 put(lose,b);put(b,gain);flips.push([lose,b],[b,gain]);
}
for(const [b,gain] of [[9,0],[10,0],[11,0],[12,2]])flips.push([b,gain]);
for(let a=9;a<13;a++)for(let b=13;b<n;b++)put(b,a);
const deg=()=>A.map(r=>r.reduce((s,x)=>s+x,0));
for(let a=9;a<13;a++){let needed=[8,8,7,6][a-9]-deg()[a];assert.ok(needed>=0&&needed<=32);for(let b=13;b<13+needed;b++)put(a,b);}
for(let a=0;a<5;a++){let needed=first[a]-1-deg()[a];assert.ok(needed>=0&&needed<=32);for(let b=13;b<13+needed;b++)put(a,b);}
const C3=()=>{let c=0;for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let d=b+1;d<n;d++)if(A[a][b]===A[b][d]&&A[b][d]===A[d][a])c++;return c;};
const d0=deg(),b=C3();
assert.deepEqual(d0.slice(0,5),first.map(x=>x-1));assert.deepEqual(d0.slice(9,13),[8,8,7,6]);
for(let [a,b] of flips){assert.equal(A[a][b],1);put(b,a);}
assert.deepEqual(deg().slice(0,5),last.map(x=>x-1));assert.equal(C3(),b);
console.log({triangles:b,flips:flips.length,vertices:n});
