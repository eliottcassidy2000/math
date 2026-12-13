import assert from 'node:assert/strict';
const n=1000;
const known=[[2,0,2,0],[2,2,4,2],[5,1,3,1],[2,0,2,0]];
function signature(d){
 const blockers=new Set([2*n-1]);if(d)blockers.add(2*n-1+2*d);
 const used=new Set(),result=[0,0,0,0];let prev=n-1;
 for(let i=n;i<n+d+20;i++){
   let v=n+(i-n)%2;while(used.has(v)||blockers.has(prev+v))v+=2;
   used.add(v);result[0]+=Number(v!==i);result[1]+=Number(Math.abs(v-i)>2);
   result[2]+=Number(Math.abs(v-prev)>1);result[3]+=Number(Math.abs(v-prev)>3);prev=v;
 }
 return result;
}
for(let d=0;d<=64;d++)assert.deepEqual(signature(d),known[d]??[4,0,4,0]);
console.log('65 exact block profiles');
