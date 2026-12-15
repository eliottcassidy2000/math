// node project11_compositum_joint_loss_replay.js
// F64 = F2[z]/(z^6+z+1), F4 and F8 inside F64.
const assert=require("node:assert/strict");
const mul=(a,b)=>{let c=0;for(;b;b>>=1){if(b&1)c^=a;a<<=1;if(a&64)a^=67;}return c;};
const pow=(a,n)=>{let c=1;for(;n;n>>=1){if(n&1)c=mul(c,a);a=mul(a,a);}return c;};
let hist={},tests=0,blocks=0;
for(let r=1;r<=3;r++){
 let n=0;const h={};
 for(let first=0;first<r;first++)for(let code=0;code<64**(r-first-1);code++){
  const v=Array.from({length:r},(_,j)=>j<first?0:j===first?1:(code>>(6*(j-first-1)))&63);
  if([4,8].some(q=>v.every(x=>pow(x,q)===x)))continue;
  let span=new Set([0]);for(let x of v)span=new Set([...span,...[...span].map(y=>x^y)]);
  const d=Math.log2(span.size);h[d]=(h[d]??0)+1;n++;
 }
 hist[r]={n,h};
}
assert.deepEqual(hist[2],{n:54,h:{2:54}});
assert.deepEqual(hist[3],{n:4074,h:{2:378,3:3696}});
for(let g=2;g<=28;g++)for(let m=2;m<=g;m++)if(g%m===0)for(let k=1;k<=25;k++){
 for(let d=Math.ceil(m*k/(m-1));d<=g*k;d++){
  let parts=[],K=k;
  if(d<=2*k){for(let j=d-k;j>0;j--){let s=Math.min(m-1,K-j+1);parts.push([s,s+1]);K-=s;}}
  else {let e=d-2*k;for(let j=0;j<k;j++){let b=Math.min(g-2,e);parts.push([1,2+b]);e-=b;}}
  assert.equal(parts.reduce((s,p)=>s+p[0],0),k);
  assert.equal(parts.reduce((s,p)=>s+p[1],0),d);
  assert.ok(parts.every(([c,l])=>c===1?l<=g:l===c+1&&l<=m));
  tests++;blocks+=parts.length;
 }
}
console.log({hist,tests,blocks});