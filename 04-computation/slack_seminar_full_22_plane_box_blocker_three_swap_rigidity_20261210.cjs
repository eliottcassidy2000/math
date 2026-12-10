'use strict';
const mul=(a,b)=>{let v=0;for(let i=0;i<3;i++){if(b>>i&1)v^=a;a<<=1;if(a&8)a^=11;}return v;},tr=x=>x^mul(x,x)^mul(mul(x,x),mul(x,x));
const B=[0];for(let x=1;x<8;x++)for(const[a,b]of [[1,1],[2,3],[7,2]])B.push(64*x+8*mul(x,a)+mul(x,b));
const K=new Set(B), out=Array.from({length:512},(_,i)=>i).filter(x=>!K.has(x));
const T=Array.from({length:8},(_,a)=>Array.from({length:8},(_,b)=>tr(mul(a,b))));
const C=Array(512).fill(0n);
let off=0;for(let u=1;u<8;u++)for(let v=1;v<8;v++)for(let w=1;w<8;w++){for(let p=0;p<512;p++)C[p]|=1n<<BigInt(off+(T[u][p>>6]|T[v][(p>>3)&7]<<1|T[w][p&7]<<2));off+=8;}
const full=(1n<<2744n)-1n;if(B.reduce((z,p)=>z|C[p],0n)!==full)throw Error("base not blocker");
const U=B.map(r=>full^B.reduce((z,p)=>r===p?z:z|C[p],0n));
const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
const result=[];
for(let i=0;i<22;i++){
 const m=U[i], target=pop(m), low=out.map(x=>C[x]&m), n=low.map(pop), cap=Math.max(...n);
 let checked=new Set(),maxRepair=0;
 for(let a=0;a<out.length;a++)for(let b=a+1;b<out.length;b++)if((low[a]|low[b])===m)throw Error("two-site repair");
 for(let a=0;a<out.length;a++)if(n[a]>=Math.ceil(target/3))for(let b=0;b<out.length;b++)if(a!==b){
  const rem=m&~(low[a]|low[b]);if(pop(rem)>cap)continue;
  for(let c=b+1;c<out.length;c++)if(a!==c&&(rem&~low[c])===0n){
   const t=[a,b,c].sort((a,b)=>a-b),key=t[0]*250000+t[1]*500+t[2];if(checked.has(key))continue;checked.add(key);
   const union=C[out[a]]|C[out[b]]|C[out[c]];
   maxRepair=Math.max(maxRepair,U.filter(r=>(r&~union)===0n).length);
  }
 }
 const expected=i===0?[28,21,1]:[19,96,1], got=[target,checked.size,maxRepair];
 if(got.join()!==expected.join())throw Error("profile "+i);
 result.push(got);
}
console.log(JSON.stringify(result));

