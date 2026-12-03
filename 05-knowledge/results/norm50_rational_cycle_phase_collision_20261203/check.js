const assert=require("node:assert/strict");
const g=t=>(t*t-29)/4;
const A=[1,7], B=[-5,5];
const s=t=>t.reduce((a,b)=>a+b,0), norm=v=>s(v.map(x=>x*x));
assert.deepEqual([(3*A[0]-4*A[1])/5,(4*A[0]+3*A[1])/5],B);
assert.equal(norm(A),50);assert.equal(norm(B),50);
let X=A,Y=B;
for(const [a,b] of [[-2,-2],[4,-14],[-8,10],[-2,-2], [4,-14],[-8,10]]){
 [X,Y]=[X.map(g),Y.map(g)];assert.equal(s(X),a);assert.equal(s(Y),b);
}
assert.equal(s(A.map(x=>x**4))-s(B.map(x=>x**4)),1152);
for(let t=-100;t<=100;t++){
 assert.equal((t*t-29)*(t+3)-4*(t-13),(t+7)*(t-5)*(t+1));
}
const P=[-7,5,-1],sq=P.map(y=>4*y+29);
const sums=[];
for(let i=0;i<P.length;i++)for(let j=i;j<P.length;j++)sums.push(sq[i]+sq[j]);
assert.deepEqual(sums.sort((a,b)=>a-b),[2,26,50,50,74,98]);
const phi=x=>(x*x*x-x)/6;
for(let c=9;c<100;c++){
 const score=([a,b])=>phi(c+a)+phi(c-a)+phi(c+b)+phi(c-b);
 assert.equal(score(A),score(B));
}
let x=-7,y=1;
for(let n=0;n<6;n++){
 assert.equal((x+y)**2+12*y*y,48);
 [x,y]=[(x-13*y)/4,(x+3*y)/4];
 if(n===2)assert.deepEqual([x,y],[7,-1]);
}
assert.deepEqual([x,y],[-7,1]);
console.log("OK: norm, rational cycle, phase readouts and lift");
