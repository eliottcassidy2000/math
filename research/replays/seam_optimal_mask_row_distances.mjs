const parity=n=>{let p=0;for(;n;n&=n-1)p^=1;return p};
const data=[
 [[0,1,3,4,5,6,7,2]],
 [[0,1,2,3],[0,2,3,1]],
 [[0,1],[0,1],[0,1],[1,0]]
];
for(let r=0;r<=2;r++){
 const h=3-r,q=1<<h,m=1<<r;
 const fs=data[r], A=[], u=new Uint8Array(64);
 const E=d=> +((((d>>(2*h))&(m-1))===0) && (+((d&(q-1))===0)+ +(((d>>h)&(q-1))===0)===1));
 for(let t=0;t<m;t++)for(let a=0;a<q;a++)for(let z=0;z<m;z++)
  A.push(a|(fs[t][a]<<h)|(t<<(2*h))|(z<<(2*h+r)));
 const Z=new Set(A);
 for(let x=0;x<64;x++)if(!Z.has(x)){
  const poss=[];
  for(let l=0;l<64;l++)if(A.every(y=>parity(l&(x^y))===E(x^y)))poss.push(l);
  if(poss.length!==1||poss[0]===0)throw Error(JSON.stringify({r,x,poss}));
  u[x]=poss[0];
 }
 for(let x=0;x<64;x++)for(let y=0;y<x;y++)
  if(parity((u[x]^u[y])&(x^y))!==E(x^y))throw Error(JSON.stringify({r,x,y}));
 console.log(JSON.stringify({r,changed:64-Z.size,all2016Pairs:true}));
}

