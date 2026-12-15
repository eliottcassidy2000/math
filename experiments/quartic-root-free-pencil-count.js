const assert=require('node:assert/strict');
const classes=['1,1,1,1','1,1,2','2,2','1,3','4'];
// C2 = discriminant, C4 = original, C3 = partitions, C6 = cyclic orders.
const chars=[[2,4,3,6],[0,2,1,0],[2,0,3,2],[2,1,0,0],[0,0,1,2]];
const combination=([s,t,r,c])=>5-s-3*t+r+c;
assert.deepEqual(chars.map(a=>combination(a)),[0,0,8,0,8]);
assert.equal((combination(chars[0])+combination(chars[1]))/2,0);
assert.equal((combination(chars[1])+combination(chars[2]))/2,4);
const mod=(x,p)=>((x%p)+p)%p;
const ev=(f,x,p)=>f.reduceRight((s,y)=>mod(s*x+y,p),0);
const D=[-27,-216,-6372,605956,-175628,-3232,144];
const f=[24,-50,35,-10,1],q=[1,0,0,1,0];
const tot=[];
for(const p of [11,17,19,23,31,37,41,43,47,53,59,61]){
 const val=[0,0,0,0],B=0;
 // c = infinity: four distinct split poles
 for(let j=0;j<4;j++)val[j]+=chars[0][j];
 let nonSplitBranch=0,proj=0,unit=0;
 for(let c=0;c<p;c++){
   const Q=f.map((a,i)=>mod(c*a+q[i],p));
   const roots=[...Array(p)].map((_,i)=>i).filter(x=>ev(Q,x,p)===0);
   const r=roots.length+(c===0?1:0);
   if(!r)proj++;
   if(!roots.some(x=>x))unit++;
   const discr=ev(D,c,p);
   let a;
   if(discr===0){
     assert(r===1||r===3);
     if(r===1){nonSplitBranch++;a=chars[1].map((x,i)=>(x+chars[2][i])/2);}
     else a=chars[0].map((x,i)=>(x+chars[1][i])/2);
   }else if(r===4)a=chars[0];
   else if(r===2)a=chars[1];
   else if(r===1)a=chars[3];
   else {
     assert.equal(r,0);
     const sq=[...Array(p)].some((_,x)=>x*x%p===discr);
     a=chars[sq?2:4];
   }
   for(let j=0;j<4;j++)val[j]+=a[j];
 }
 const [n2,n4,n3,n6]=val;assert.equal(n4,p+1);
 assert.equal((2*(p+1)-n2+n3+n6)/8-nonSplitBranch/2,proj);
 const e=[...Array(p)].every((_,x)=>ev([-50,35,-34,1],x,p)!==0);
 assert.equal(proj+Number(e),unit);
 tot.push({p,n2,n3,n6,nonSplitBranch,proj,unit});
}
console.log(tot);
