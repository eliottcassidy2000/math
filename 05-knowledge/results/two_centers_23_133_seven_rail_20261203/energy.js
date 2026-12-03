'use strict';

function energy(bits){
 let r=0n,p=0n,J=0n;
 for(const b0 of bits){const b=BigInt(b0);J+=b*(r+p);r=2n*r+b;p=b;}
 return J;
}
function pairEnergy(bits){
 let r=0n;
 for(let i=0;i<bits.length;i++)if(bits[i]==='1')for(let j=i+1;j<bits.length;j++)if(bits[j]==='1')r+=(1n<<BigInt(j-i-1))+(j===i+1?1n:0n);
 return r;
}
for(const [e,expected] of [[3,["111"]],[5,[]],[7,["1111","10011","11001"]],[15,["101101","11111"]],[19,[]],[21,["1000101","1010001"]],[23,[]],[133,["101010011","110010101"]]]){
 const a=[];
 for(let n=2;2**(n-2)<=2*e;n++)for(let w=0;w<2**(n-2);w++){
  const bits=n===2?"11":"1"+w.toString(2).padStart(n-2,"0")+"1";
  const J=energy(bits);if(J!==pairEnergy(bits))throw Error("recursive energy");
  if(J===BigInt(2*e))a.push(bits);
 }
 if(String(a.sort())!==String(expected.sort()))throw Error("wrong energy class");
 console.log({e,a});
}
