const assert=x=>{if(!x)throw Error("assertion failed")};
const mod=(x,n)=>(x%n+n)%n;
const points=[];
for(let x=0;x<7;x++)for(let y=0;y<7;y++)points.push([x,...Array.from({length:7},(_,s)=>mod(y-s*x,7))]);
for(let i=0;i<49;i++)for(let j=0;j<i;j++)assert(points[i].filter((x,p)=>x===points[j][p]).length===1);
for(let p=0;p<8;p++)for(let j=0;j<7;j++)assert(points.filter(x=>x[p]===j).length===7);
for(let k=2;k<=7;k++){
 const cells=Array.from({length:8*k},(_,i)=>[Math.floor(i/k),i%k]);
 const freq=new Map();
 function key([b,i],[c,j]){
  const u=Array(8+k).fill(0);u[b]++;u[c]--;u[8+i]++;u[8+j]--;return u.join(',');
 }
 for(const p of cells)for(const q of cells)if(p!==q){
  const s=key(p,q);freq.set(s,(freq.get(s)||0)+1);
 }
 for(const p of cells)for(const q of cells)if(p!==q)assert(freq.get(key(p,q))===(p[0]===q[0]?8:p[1]===q[1]?k:1));
}
assert(1+8*6===57-8);
assert(7*42%49===0);
for(let t=0;t<=49;t++)assert((294+t)%49!==0||t===0||t===49);
assert(8*7+8+1===65&&8*8+1===65&&4*8-3===29&&8-32!==0);
console.log("Affine-plane tie, component/branch recovery multiplicities, and degree-eight arithmetic verified.");
