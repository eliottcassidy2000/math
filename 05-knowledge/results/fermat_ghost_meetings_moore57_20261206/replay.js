'use strict';
const assert=require('node:assert/strict');
function step(x,s){let y=3n*x+s,a=0;while(y%2n===0n){y/=2n;a++;}return [y,a];}
function run(x,s,k){const v=[];while(k--){const [y,a]=step(x,s);x=y;v.push(a);}return [x,v];}
function pow(a,n,m){let x=1n;while(n){if(n%2n)x=x*a%m;a=a*a%m;n/=2n;}return x;}
for(let a=1;a<=32;a++)for(const b of [1n,3n,5n,7n]){
 const A=BigInt(a),x=1n+(b<<A),y=1n+(b<<(2n*A));
 const [xp,vx]=run(x,-1n,a),[yp,vy]=run(y,1n,a);
 let z=b*3n**A+1n,t=0;while(z%2n===0n){z/=2n;t++;}
 assert.equal(xp,z);assert.equal(yp,z);
 assert(vx.slice(0,-1).every(v=>v===1));assert(vy.slice(0,-1).every(v=>v===2));
 assert.equal(vx.at(-1),t+1);assert.equal(vy.at(-1),t+2);
}
const hits=[];
for(let a=1;a<=12;a++){const A=BigInt(a),x=1n+(1n<<A),[u]=run(x,-1n,a);
 if([1n,5n,7n,17n,25n,37n,55n,41n,61n,91n].includes(u))hits.push([a,Number(u)]);
}
assert.deepEqual(hits,[[1,1],[2,5],[3,7],[4,41],[5,61]]);
const table=[];
for(let j=0;j<=5;j++){
 const A=2**j,M=(1n<<BigInt(A))+1n;
 const [y]=run(M,-1n,A);let x=M,i=0;
 if(![5n,17n].includes(M)){do{[x]=step(x,-1n);i++;}while(x>=M&&i<1000);}
 const y2=pow(3n,(M-1n)/2n,M);
 table.push([j,Number(M),Number(y),i,Number(x),y2===M-1n]);
 if(j>=1){const c=(3n**BigInt(A)-1n)/(4n*BigInt(A));
 assert.equal(y,1n+(c<<BigInt(j+1)));assert.equal(c%4n,1n);
 const [,v]=run(y,-1n,j);assert(v.every(x=>x===1));}
}
assert.deepEqual(table.slice(0,5),[[0,3,1,1,1,false],[1,5,5,0,5,true],[2,17,41,0,17,true],[3,257,3281,23,175,true],[4,65537,21523361,39,28795,true]]);
assert.equal(table[5][5],false);
assert.deepEqual(run(5n,-1n,2),[5n,[1,2]]);
assert.deepEqual(run(17n,-1n,7),[17n,[1,1,1,2,1,1,4]]);
console.log(table);
console.log('signed meetings and finite controls verified');

for(let t=3n;t<=101n;t+=2n){const d=(t*t+3n)/4n;
 assert.equal(step(t,-1n)[0]===d,t===5n);
 assert.equal(step(d,-1n)[0]===t,t===5n);
}
assert.equal((3n**8n+1n)/2n,17n*193n);
