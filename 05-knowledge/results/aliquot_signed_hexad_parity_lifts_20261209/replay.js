"use strict";
// All transitions exact: values are integers under 3*8569^2 < 2^53.
const M=8569,I2=(M+1)/2, headings=[1,8,7,18,11,12];
const assert=(x,s)=>{if(!x)throw Error(s)};
const E=Array.from({length:M},(_,b)=>b*I2%M);
const O=Array.from({length:M},(_,b)=>(3*b+1)*I2%M);
const arr=L=>Array.from({length:L+1},()=>new Uint8Array(M));
const mod=(a,n)=>(a%n+n)%n;
function read(L,positions,minority){
  let a=1,b=0,o=0;
  for(let j=0;j<L;j++){
     const bit=positions.includes(j)?minority:1-minority;
     o+=bit;a=a*(bit?3:1)*I2%M;b=(bit?O:E)[b];
  }
  assert((a+b)%11===1&&b%779===0&&[1,40].includes(a%41),"carrier");
  return {L,o,a,b,h:headings.indexOf(a%19),sign:a%41===1?1:-1};
}
const W15=[3,8,11,12,13,14];
const finite=[
 [0,"0+"],[5,""],[10,""],[15,"3-"],[20,"4+"],[25,"5-"],
 [30,"0+ 2- 4-"],[35,"1- 5+"],[40,"0- 2+ 4-"],[45,"1+ 3- 5+ 5-"],
 [50,"0+ 0- 2- 4+"],[55,"1+ 1- 3+ 5-"],[60,"0+ 2+ 2- 4+ 4-"],
 [65,"1+ 1- 3+ 3- 5+"],[70,"0+ 0- 2+ 2- 4+ 4-"],[75,"1+ 1- 3+ 3- 5+ 5-"],
 [80,"0+ 0- 2+ 2- 4+ 4-"]
];
let V=arr(0),levels=[];V[0][0]=1;
for(let L=0,Linv=1;L<=80;L++,Linv=Linv*I2%M){
   const seen=new Set();
   for(let o=0,a=Linv;o<=L;o++,a=a*3%M){
     const h=headings.indexOf(a%19),s=(a%41===1?"+":a%41===40?"-":"");
     if(h<0||!s)continue;
     const b=779*mod(1-a,11)*5%M;
     if(V[o][b])seen.add(h+s);
   }
   if(L%5===0)levels.push([L,[...seen].sort().join(" ")]);
   else assert(!seen.size,"only lengths divisible by 5");
   if(L===80)break;
   const W=arr(L+1);
   for(let o=0;o<=L;o++)for(let i=0;i<M;i++)if(V[o][i]){W[o][E[i]]=1; W[o+1][O[i]]=1;}
   V=W;
}
assert(JSON.stringify(levels)===JSON.stringify(finite),"exact short length table");
const fifteen=read(15,W15,1), twenty=read(20,[0,1,7,10,11,12,13,15],1);
const short=[read(45,W15,1),read(45,[24,40,44],0)];
const strict=[read(190,[0,2,11,14],1),read(190,[110,175,185,187,188,189],0)];
assert(fifteen.h===3&&fifteen.sign===-1&&twenty.h===4&&twenty.sign===1,"15/20");
assert(short.every(x=>x.h===5)&&short[0].sign===-short[1].sign,"45");
assert(strict.every(x=>x.h===2)&&strict[0].sign===-strict[1].sign
  &&(strict[0].a-strict[1].a)%209===0&&(strict[0].b-strict[1].b)%209===0,"190");
console.log(JSON.stringify({levels,fifteen,twenty,short,strict}));
