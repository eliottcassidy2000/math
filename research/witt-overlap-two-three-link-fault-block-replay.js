"use strict";
function cost(n,E,limit=Infinity){
 let ans=Infinity;
 const k=n/3,type=i=>Math.floor(i/k),req=k-1;
 const C=Array.from({length:3},(_,i)=>[0,1,2].filter(j=>i!==j));
 const ends=E.map(e=>[Math.floor(e/n),e%n]);
 for(let D=0;D<1<<n;D++){
  let x=D,size=0;while(x){x&=x-1;size++;}if(size!==req)continue;
  const V=Array.from({length:n},(_,i)=>i).filter(i=>!(D>>i&1));
  const live=ends.filter(([a,b])=>!(D>>a&1)&&!(D>>b&1));
  const index=Array(n).fill(-1);V.forEach((v,i)=>index[v]=i);
  for(let X=0;X<1<<V.length;X++){
   let t=0;for(const [u,v] of live)t+=Number(C[type(u)][X>>index[u]&1]!==C[type(v)][X>>index[v]&1]);
   if(t<ans){ans=t;if(t<limit)return ans;}
  }
 }
 return ans;
}
const e=(a,b,n)=>Math.min(a,b)*n+Math.max(a,b);
const all=n=>{const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(Math.floor(i/(n/3))!==Math.floor(j/(n/3)))E.push(e(i,j,n));return E};
const six=all(6).filter(x=>![e(0,2,6),e(1,4,6),e(3,5,6)].includes(x));
const N=9;const caps=all(N);
const d4=caps.filter(x=>!Array.from({length:3},(_,i)=>[e(i,i+3,N),e(i,i+6,N),e(i+3,i+6,N)]).flat().includes(x));
const C=[0,3,6,1,4,7,2,5,8];const bas=C.map((x,i)=>e(x,C[(i+1)%9],9));const more=caps.filter(x=>!bas.includes(x));let ans=null,count=0;
function test(L,j){if(ans)return;if(L.length<5){for(let i=j;i<=more.length-(5-L.length);i++)test([...L,more[i]],i+1);return;}
 const z=[...bas,...L],d=Array(9).fill(0);for(const x of z){d[x%9]++;d[Math.floor(x/9)]++;}if(Math.min(...d)<3)return;
 count++;if(cost(9,z,3)>=3)ans=z;
}
test([],0);
const out={six,c6:cost(6,six),c9:ans&&cost(9,ans),ans,count,d4,r4:cost(9,d4),quad6:cost(6,all(6))};
if([out.c6,out.c9,out.r4,out.quad6].join()!=="3,3,4,4")throw Error("wrong gadget distances");
console.log(out);
