'use strict';
const assert=require('node:assert/strict');
function comb(n,k){if(k<0||k>n)return 0n;let c=1n;for(let i=1;i<=k;i++)c=c*BigInt(n-i+1)/BigInt(i);return c;}
function traceL(k,f){
  if(k%2===0)return 270n*comb(k,k/2);
  return 10n*(f-1n)*comb(k,(k-5)/2);
}
function seq(x,n){let a=2n,b=x;for(let j=2;j<=n;j++)[a,b]=[b,x*b-51n*a];return b;}
function shiftPoly(n){
  let a=[2n],b=[-1n,-1n];
  for(let j=2;j<=n;j++){
    const c=Array(j+1).fill(0n);
    for(let i=0;i<b.length;i++){c[i]-=b[i];c[i+1]-=b[i];}
    for(let i=0;i<a.length;i++)c[i]-=51n*a[i];
    [a,b]=[b,c];
  }
  return b;
}
const expected=[[36383149n,-1n],[1518993850n,5n],[64055016575n,235n],
                [2859970044800n,-1460n],[129672899664275n,-32105n]];
for(let j=5;j<=9;j++){
  const cycles=f=>{
    const tr=seq(52n,j)+1454n*seq(7n,j)+1245n*seq(-8n,j)
      +shiftPoly(j).reduce((s,a,k)=>s+a*traceL(k,f),0n)
      +(j%2===0?148500n:0n);
    assert.equal(tr%BigInt(2*j),0n);
    return tr/BigInt(2*j);
  };
  const [c,m]=expected[j-5];
  assert.equal(cycles(0n),c); assert.equal(cycles(1n)-c,m);
  console.log(j,String(c),String(m));
}
