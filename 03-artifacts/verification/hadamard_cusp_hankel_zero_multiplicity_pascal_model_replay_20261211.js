const assert=require('node:assert/strict');
function c(n,k){if(k<0||k>n)return 0n;let z=1n;for(let j=1;j<=k;j++)z=z*BigInt(n+1-j)/BigInt(j);return z;}
let n=0;
for(let m=1;m<=32;m++)for(let i=0;i<m;i++)for(let j=0;j<m;j++){
  let z=0n;for(let r=0;r<m;r++)z+=c(r,i)*c(m-1-r,j);
  assert.equal(z,c(m,i+j+1));
  assert.equal(c(m,i+m-j),c(m,j-i));
  n++;
}
console.log(n+' exact Pascal/Laguerre coefficient identities.');