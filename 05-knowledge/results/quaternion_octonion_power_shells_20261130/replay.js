const assert=require('node:assert/strict');
const B=8;
function poly(t,n,k,start){
  if(k===0)return start;
  let a=start,b=t;for(let j=2;j<=k;j++)[a,b]=[b,t*b-n*a];return b;
}
function scan(d,den,ev,cb){
 for(let parity of [0,1]){
 const x=[];
 function visit(norm,sum){
   if(x.length===d){
     if(norm%den|| (ev&&sum%4))return;
     cb(norm/den,ev?(x[0]-x[1])/2:x[0]);return;}
   const lim=Math.floor(Math.sqrt(den*B-norm));
   for(let k=-lim;k<=lim;k++)if((k&1)===parity){x.push(k);visit(norm+k*k,sum+k);x.pop();}
 }visit(0,0);
 }
}
function hist(){return new Array(B+1).fill(0n);}
const H4=hist(), H8=hist(), U6=hist(), U8=hist(), O4=hist(), O8=hist(), shells=hist();
scan(4,4,false,(n,t)=>{let a=BigInt(t),b=BigInt(n);
 H4[n]+=poly(a,b,4,2n);H8[n]+=poly(a,b,8,2n);U6[n]+=poly(a,b,6,1n);U8[n]+=poly(a,b,8,1n);
});
scan(8,8,true,(n,t)=>{let a=BigInt(t),b=BigInt(n);shells[n]++;
 O4[n]+=poly(a,b,4,2n);O8[n]+=poly(a,b,8,2n);
});
function etaProduct(factors){
 let t=hist();t[1]=1n;
 for(let [k,e] of factors)for(let j=k;j<=B;j+=k)for(let copy=0;copy<e;copy++)for(let i=B;i>=j;i--)t[i]-=t[i-j];
 return t;
}
function sig(n){if(!Number.isInteger(n))return 0n;let s=0n;for(let d=1;d<=n;d++)if(n%d===0)s+=BigInt(d);return s;}
const D=etaProduct([[1,8],[2,8]]), delta=etaProduct([[1,24]]);
for(let n=1;n<=B;n++){
 const z=BigInt(n);let out=0n,pure=0n;
 for(let j=1;j<=n;j++){out+=D[n-j]*24n*(sig(j)-sig(j/2));pure+=D[n-j]*24n*(sig(j)-2n*sig(j/2));}
 assert.equal(H4[n],0n);assert.equal(H8[n],32n*out);
 assert.equal(U6[n],24n*D[n]);assert.equal(U8[n],24n*(D[n]+pure));
 assert.equal(5n*O4[n],3n*z*z*shells[n]);
 assert.equal(O8[n],144n*delta[n]);
}
console.log('n / Hurwitz quartic / Hurwitz eighth / octavian quartic / octavian eighth / octavian shell:');
for(let n=1;n<=B;n++)console.log([String(n),...[H4,H8,O4,O8].map(x=>String(x[n]/2n)),String(shells[n])].join('\t'));
const cyc=[[1,2,3],[1,4,5],[2,4,6],[3,4,7],[2,5,7],[3,6,5],[1,7,6]];
function mul(a,b){let c=new Array(8).fill(0);for(let i=0;i<8;i++)for(let j=0;j<8;j++)if(a[i]&&b[j]){
 let k=i^j,sign=i===0||j===0?1:i===j?-1:cyc.some(([x,y,z])=>(i===x&&j===y)||(i===y&&j===z)||(i===z&&j===x))?1:-1;c[k]+=sign*a[i]*b[j];
}return c;}
function e(...is){return Array.from({length:8},(_,i)=>Number(is.includes(i)));}
let x=e(0,1),y=e(2),z=e(4),w=e(0,6,7),a=mul(mul(mul(x,y),z),w),b=mul(mul(x,mul(y,z)),w);
const norm=a=>a.reduce((x,y)=>x+y*y,0);
assert.equal(a[0],-2);assert.equal(b[0],0);assert.equal(norm(a),6);assert.equal(norm(b),6);
for(let [p,q,r] of [[4,-28n,36n],[8,272n,1296n]]){
 assert.equal(poly(BigInt(2*a[0]),6n,p,2n)/2n,q);
 assert.equal(poly(BigInt(2*b[0]),6n,p,2n)/2n,r);
}
console.log('Four-factor test: fourth traces -28/36; eighth traces 272/1296.');
