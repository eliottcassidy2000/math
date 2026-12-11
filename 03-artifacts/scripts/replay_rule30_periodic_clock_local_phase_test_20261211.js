const assert=require('node:assert/strict');
let tests=0;
for(let j=1;j<=11;j++)for(let v=0;v<1<<(j+1);v++){
 let seen=0;
 for(let a=0;a<1<<j;a++){
  let f=v,k=a;
  for(let i=0;i<2*j-1;i++)[f,k]=[k,(f>>1)^(k|f)];
  seen|=1<<(k&1);
  if(seen===3)break;
 }
 if(j===1&&v&1)assert.equal(seen,1<<(v>>1^1));
 else assert.equal(seen,3);
 tests++;
}
console.log(tests);
