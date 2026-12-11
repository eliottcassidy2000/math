import assert from 'node:assert/strict';
function valid(w,k,partial=false) {
  for(let i=0;i<k;i++){
    const p=[...w].filter(c=>Math.floor(c/4)===i).map(c=>c%4);
    if(!partial&&p.length!==4)return false;
    if(p.length>=2&&p[0]+p[1]===3)return false;
  }
  return true;
}
function bfs(k,start){
 const d=new Map([[start,0]]),Q=[start];
 for(let t=0;t<Q.length;t++){
  const w=Q[t];
  for(let i=0;i<w.length-1;i++){
   const u=w.slice(0,i)+w[i+1]+w[i]+w.slice(i+2);
   if(!d.has(u)&&valid(u,k)){d.set(u,1+d.get(w));Q.push(u);}
  }
 }
 return d;
}
const a=bfs(1,'0132'),b=bfs(2,'01324576');
assert.equal(a.size,16);assert.equal(a.get('3201'),6);assert.equal(b.size,17920);
assert.equal(b.get('32017645'),12);assert.equal(b.get('76453201'),28);
console.log({one:a.size,two:b.size,distances:[6,12,28]});