// Run with node replay.js.
const assert=require('node:assert/strict');

const P=n=>[n*(n+1n)*(n+2n)/6n,n**3n,(2n*n**3n+n)/3n,n*(5n*n*n-5n*n+2n)/2n,n*(9n*n*n-9n*n+2n)/2n];
const S=u=>u.reduce((a,b)=>a.map((v,j)=>v+P(BigInt(b))[j]),[0n,0n,0n,0n,0n]);
const checks=[[[2,3,6],[1,5,5]],[[132,133,6],[124,140,13]],[[58,69,9],[64,64,4]]].map(([x,y])=>[S(x),S(y),S(y).map((v,k)=>v-S(x)[k])]);
const del=(x,y)=>S(y).map((b,i)=>b-S(x)[i]);
for(let d=2n;d<100n;d++){const z=d*d;assert.deepEqual(del([z-d,z-1n,z+d],[z-d-1n,z+1n,z+d-1n]),[1n,0n,0n,-5n,-9n]);}
let X=440n,Y=254n;
for(let i=0;i<20;i++){
 assert.equal(X*X-3n*Y*Y,52n);assert.equal(X%24n,8n);assert.equal(Y%4n,2n);
 const s=(X-2n)/3n,d=Y/2n,a=(7n*s+2n)/8n+4n,b=(s+d-7n)/2n,c=(s-d-7n)/2n;
 assert(a>8n&&b>0n&&c>0n);
 assert.deepEqual(del([a,b,c],[a-8n,b+7n,c+7n]),[0n,0n,2n,16n,24n]);
 [X,Y]=[97n*X+168n*Y,56n*X+97n*Y];
}
[X,Y]=[147n,60n];
for(let i=0;i<20;i++){
 assert.equal(X*X-6n*Y*Y,9n);assert.equal(X%12n,3n);assert.equal(Y%2n,0n);
 const s=(X-1n)/2n,d=Y,a=(5n*s+1n)/6n+3n,b=(s+d-5n)/2n,c=(s-d-5n)/2n;
 assert(a>6n&&b>0n&&c>0n);
 assert.deepEqual(del([a-6n,b+5n,c+5n],[a,b,c]),[0n,2n,0n,-4n,-4n]);
 [X,Y]=[5n*X+12n*Y,2n*X+5n*Y];
}
console.log('All three independent Platonic edits verified at their exact positive rows.');
