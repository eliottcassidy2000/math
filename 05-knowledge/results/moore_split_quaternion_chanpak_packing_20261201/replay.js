"use strict";
const assert=require("node:assert/strict");
const pop=Array.from({length:256},(_,x)=>x.toString(2).replace(/0/g,"").length);
function board(n,mask){
  let a=Array(n).fill(0),k=0;
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,k++){
    if(mask>>k&1)a[j]|=1<<i;else a[i]|=1<<j;
  }
  return a;
}
function strong(a){
  const n=a.length,F=(1<<n)-1;
  for(const reverse of [false,true]){
    let seen=1;
    for(let k=0;k<n;k++)for(let i=0;i<n;i++){
      if(reverse){if(a[i]&seen)seen|=1<<i;}
      else if(seen>>i&1)seen|=a[i];
    }
    if(seen!==F)return false;
  }
  return true;
}
function profile(a){
  const n=a.length,cs=[[],[],[],[],[],[]];
  for(let i=0;i<n;i++){
    function extend(j,b,k){
      if((k===3||k===5)&&(a[j]>>i&1))cs[k].push(b);
      if(k===5)return;
      let next=a[j]&~b&~((1<<(i+1))-1);
      while(next){const bit=next&-next;next^=bit;extend(31-Math.clz32(bit),b|bit,k+1);}
    }
    extend(i,1<<i,1);
  }
  let p=0;
  for(let i=0;i<cs[3].length;i++)for(let j=i+1;j<cs[3].length;j++)
    if(!(cs[3][i]&cs[3][j]))p++;
  return [cs[3].length,cs[5].length,p];
}
function paths(a){
  const n=a.length,N=1<<n;
  const d=new Uint32Array(N*n);
  for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
  for(let b=1;b<N;b++)for(let j=0;j<n;j++)if(d[b*n+j]){
    let next=a[j]&~b;
    while(next){const bit=next&-next;next^=bit;d[(b|bit)*n+31-Math.clz32(bit)]+=d[b*n+j];}
  }
  return d.slice(-n).reduce((x,y)=>x+y,0);
}
for(const [n,expect] of [[3,[3]],[4,[5]],[5,[9,11,13,15]],[6,[15,17,19,23]]]){
  const values=new Set();
  for(let m=0;m<1<<(n*(n-1)/2);m++){
    const a=board(n,m);
    if(!strong(a))continue;
    const [c,f,p]=profile(a),h=paths(a);
    assert.equal(h,1+2*c+2*f+4*p);
    if(h<=23)values.add(h);
  }
  assert.deepEqual(Array.from(values).sort((x,y)=>x-y),expect);
}
for(const [n,mask,ex,hh] of [[6,20,[5,4,0],19],[6,84,[5,4,1],23],[5,4,[2,0,0],5],[5,260,[3,1,0],9]]){
  assert.deepEqual(profile(board(n,mask)),ex);
  assert.equal(paths(board(n,mask)),hh);
}
assert.equal(20^84,64);assert.equal(4^260,256);
for(const [n,mask,h] of [[7,350623,35],[7,381726,49],[8,263674393,63],[8,196301883,343]]){
  const a=board(n,mask);
  assert.equal(paths(a),h);
  assert(strong(a));
}
for (let n=3;n<=8;n++){
 const mask=1<<(n-2); // reverse the arc {0,n-1} from the forward order
 assert.equal(paths(board(n,mask)),1+2**(n-2));
}
const mult=(a,b)=>a.map(row=>b[0].map((_,j)=>row.reduce((s,v,k)=>s+v*b[k][j],0)));
const I=[[1,0],[0,1]],Z=[[1,0],[0,-1]],X=[[0,1],[1,0]],J=mult(Z,X);
const neg=a=>a.map(row=>row.map(x=>x?-x:0));
assert.deepEqual(mult(Z,Z),I);assert.deepEqual(mult(X,X),I);
assert.deepEqual(mult(X,Z),neg(J));assert.deepEqual(mult(J,J),neg(I));
for(const [d,z,r] of [[2,[],[5]],[3,[2],[3]],[7,[2,3],[5]],[57,[2,7],[3,5]]]){
  const p=[2,3,5,7];
  assert.deepEqual(p.filter(x=>(d-1)%x===0),z);
  assert.deepEqual(p.filter(x=>(4*d-3)%x===0),r);
}
console.log("Verified the small strong cores, exact pack flips, composite seeds, and Clifford/prime controls.");

