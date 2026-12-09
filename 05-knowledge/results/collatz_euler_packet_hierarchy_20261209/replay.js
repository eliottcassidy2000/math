"use strict";
// Run with node replay.js; no dependencies.
const assert=(x,m)=>{if(!x)throw Error(m)};
function v2(x){let j=0;while(x%2===0){x/=2;j++}return j}
const T=x=>x%2?(3*x+1)/2:x/2;
function oddRun(x){let j=0;while(x%2){++j;x=T(x)}return j}
let polys=0,halves=0,returns=0,clock=0;
for(let x=0;x<100000;x++)assert(oddRun(x)===v2(x+1),'odd run '+x);
for(let m=2;m<=9;m++){
  const B=2**m,k=B-1,N=4*B;
  const a=Array.from({length:N},(_,i)=>+(v2(i+1)%m===0));
  for(let i=0;i<N;i++){
    assert(a[i]===+(i%2===0||(i%B===k&&a[(i-k)/B]===1)),'exponent section');
    const f=(j)=>a[j]||0;
    const h=f(i)-f(i-2)-f(i-k)+f(i-k-2);
    if(i<k+2)assert(h===+(i===0),'Euler factors');
    if(i===k+2)assert(h===-1,'first residual');
    polys++;
  }
  let x=1;for(let j=1;j<=m;j++){x=(2*x)%k;assert((x===1)===(j===m),'Mersenne clock');clock++}
}
function rev(m,y){
  const pow=3**m, ord=2*3**(m-1);
  let z=y%pow, j=0;
  while(z!==pow-1){z=(2*z)%pow;j++;assert(j<ord,'unit orbit')}
  while(j<m)j+=ord;
  return Array.from({length:3},(_,i)=>{
    const J=BigInt(j+i*ord),Y=BigInt(y)<<J;
    const x=((Y+1n)<<BigInt(m))/BigInt(pow)-1n;
    assert(((Y+1n)<<BigInt(m))%BigInt(pow)===0n,'integrality');
    assert(x>y,'strict growth');
    let a=x;
    for(let t=0;t<m;t++){assert(a%2n===1n,'odd branch');a=(3n*a+1n)/2n}
    assert(a===Y&&a%2n===0n,'exit');
    return [x,J];
  });
}
for(let m=2;m<=5;m++)for(let y=1;y<=1000;y++)if(y%3){
  assert(rev(m,y).filter(([x])=>x%3n!==0n).length===2,'two unit repairs');returns++;
}
// Independent finite word growth check by enumerating arbitrary parity prefixes.
for(let m=2;m<=5;m++){
  const dp=[1];for(let l=1;l<=14;l++)dp[l]=dp[l-1]+(l>=m?dp[l-m]:0);
  for(let l=0;l<=14;l++){
    let n=0;
    for(let x=0;x<2**l;x++){
      let y=x,run=0,ok=true;
      for(let j=0;j<l;j++){
        if(y%2)run++;else{if(run%m)ok=false;run=0}
        y=T(y);
      }
      if(ok&&run%m===0)n++;
    }
    assert(n===dp[l],'packet word count');halves++;
  }
}
const first=rev(2,1).map(([x,j])=>[String(x),String(j)]);
console.log(JSON.stringify({first,polynomialCoefficients:polys,packetCheckRows:halves,inverseParents:returns,clockSteps:clock,initialOddRuns:100000}));