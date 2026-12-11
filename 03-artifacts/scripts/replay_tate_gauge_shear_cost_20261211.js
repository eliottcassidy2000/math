const assert=require('node:assert/strict');
let tests=0;
for(const [q,d,root] of [[3,1,1],[3,2,0],[5,2,0],[7,3,1],[9,2,0],[25,2,1]]){
 const n=q*d+root,mod=x=>(x%q+q)%q;
 const color=(i,a,b)=>{
   const u=a-i*q,v=b-i*q;if(u<0||v<0||u>=q||v>=q)return [0,0];
   if(mod(v-u)===1)return [u,1];
   if(mod(u-v)===1)return [mod(-v),q-1];return [0,0];
 };
 for(let i=0;i<d;i++){
  let unit=false;
  for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++){
   const y=mod(color(i,a,b)[1]+color(i,b,c)[1]+color(i,c,a)[1]);
   if(y===1||y===q-1)unit=true;
  }assert.ok(unit);
 }
 for(let j=0;j<d;j++)for(let t=0;t<q;t++){
  const act=a=>Math.floor(a/q)===j?j*q+mod(a-j*q+t):a;
  for(let i=0;i<d;i++)for(let a=0;a<n;a++)for(let b=a+1;b<n;b++){
   const [x,y]=color(i,a,b);
   assert.deepEqual(color(i,act(a),act(b)),[mod(x+(j===i?t:0)*y),y]);tests++;
  }
 }
}
console.log(tests);
