import assert from 'node:assert/strict';
const gcd=(a,b)=>b?gcd(b,a%b):a;
const rad=n=>{let t=0;for(let p=2;p<=n;p++)if(n%p===0){t++;while(n%p===0)n/=p;}return t;};
function test(q,a){
  const N=q.reduce((x,y)=>x*y,1);
  let hit=new Set([0]);
  for(let i=0;i<q.length;i++){
    const next=new Set();for(const x of hit)for(let j=0;j<q[i];j++)next.add((x+j*a[i])%N);hit=next;
  }
  const bad=[];for(let d=2;d<=N;d++)if(N%d===0&&!q.some((t,i)=>t*a[i]%d===0&&a[i]%d!==0))bad.push(d);
  const left=q.map((_,i)=>i);let M=N;
  for(;;){
    const k=left.findIndex(i=>M/gcd(M,a[i])===q[i]);if(k<0)break;
    M/=q[left[k]];left.splice(k,1);
  }
  assert.equal(hit.size===N,bad.length===0);
  assert.equal(M===1,bad.length===0);
  if(bad.length)assert(Math.min(...bad.map(rad))<=q.length);
  return bad;
}
const totals={};
for(const q of [[2,2,2,2],[2,2,3],[3,4],[4,4],[2,3,5],[3,3,4]]){
  const N=q.reduce((x,y)=>x*y,1);let yes=0;
  for(let n=0;n<N**q.length;n++){
    const a=q.map((_,i)=>Math.floor(n/N**i)%N);
    if(!test(q,a).length)yes++;
  }
  totals[q.join('x')]=[N**q.length,yes];
}
assert.deepEqual(test([2,3,5],[3,5,2]),[30]);
assert.deepEqual(test([3,5,7],[5,7,3]),[105]);
assert.deepEqual(test([2,3,5,7],[3*5,5*7,7*2,2*3]),[210]);
console.log(totals);
