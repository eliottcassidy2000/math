
const f=[0,0,7,11,19,37,67,131,283];
function F(d){const n=1<<d,pol=f[d];function mul(a,b){let x=0;while(b){if(b&1)x^=a;b>>=1;a<<=1;if(a&n)a^=pol;}return x;}
 function power(a,e){let r=1;while(e){if(e&1)r=mul(r,a);a=mul(a,a);e>>=1;}return r;}
 const frob=(x,j)=>power(x,1<<(j%d));
 function poly(B,x){return B.reduce((s,c,j)=>s^mul(c,frob(x,j)),0);}
 function ann(U){let a=[1];for(const x of U){const c=poly(a,x),b=Array(a.length+1).fill(0);if(!c)throw Error("dependent");for(let j=0;j<a.length;j++){b[j]^=mul(c,a[j]);b[j+1]^=mul(a[j],a[j]);}a=b;}return a;}
 function rank(cols){const B=new Map;for(let x of cols){while(x){let k=x.toString(2).length-1;if(B.has(k))x^=B.get(k);else{B.set(k,x);break;}}}return B.size;}
 function C(coeff,t,x){const y=power(2,t);return poly(coeff,mul(y,x))^mul(y,poly(coeff,x));}
 function stack(coeff,t){return rank(Array.from({length:d},(_,i)=>Array.from({length:t},(_,j)=>C(coeff,j+1,1<<i)).reduce((s,x,j)=>s|(BigInt(x)<<BigInt(j*d)),0n)));}
 let results=[];for(let r=2;r<=d;r++){
  const U=Array.from({length:d-r},(_,i)=>1<<i), L=ann(U), A=[0,...L.map(x=>mul(x,x))];
  const D=A.map((x,i)=>i?mul(x,power(frob(2,i)^2,n-2)):0);
  const got=stack(D,1);if(got!==r)throw [d,r,got];
  if(r===2){results=Array.from({length:d-1},(_,j)=>stack(D,j+1));if(results.some((x,j)=>x!==j+2))throw [d,results];}
 }
 return results;
}
console.log(Array.from({length:7},(_,i)=>[i+2,F(i+2)]));
