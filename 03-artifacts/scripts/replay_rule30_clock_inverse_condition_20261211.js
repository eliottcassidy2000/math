const assert=require('node:assert/strict');
for(let d=0,f=1,g=1;d<=8;d++,[f,g]=[g,f+g])for(let a=0;a<2;a++){
 const n=1<<d,bit=(x,t)=>(t===d?a:(x>>(d-1-t))&1);
 const J=Array.from({length:n},(_,u)=>Array.from({length:n},(_,v)=>{
  let r=1;for(let t=0;t<d;t++){const e=1-bit(v,t+1),b=bit(u,t);if(!bit(v,t)){if(b===e)return 0;}else if(b!==e)r=-r;}return r;
 }));
 const rows=Array.from({length:n},(_,v)=>Array.from({length:n},(_,u)=>u).filter(u=>Array.from({length:d},(_,t)=>!bit(v,t)||bit(u,t)===1-bit(v,t+1)).every(Boolean)));
 for(let v=0;v<n;v++)for(let j=0;j<n;j++)assert.equal(rows[v].reduce((s,u)=>s+J[u][j],0),Number(v===j));
 assert.equal(J.flat().filter(Boolean).length,3**d);
 assert.equal(Math.max(...J.map(row=>row.reduce((s,z)=>s+Math.abs(z),0))),g);
 const R=J.map(row=>row.reduce((s,z,v)=>s+Math.abs(z)*rows[v].length,0));
 assert.equal(Math.max(...R),2**(d+1)-1);assert.equal(Math.min(...R),1);
}
console.log("all inverse and norm checks passed through dimension 8");
