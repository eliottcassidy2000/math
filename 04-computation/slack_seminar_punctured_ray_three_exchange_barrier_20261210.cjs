'use strict';
const mul=(a,b)=>{let v=0;for(let i=0;i<3;i++){if((b>>i)&1)v^=a;a<<=1;if(a&8)a^=11;}return v;},tr=x=>x^mul(x,x)^mul(mul(x,x),mul(x,x));
const B=[];for(let x=1;x<8;x++)for(const[a,b]of [[1,1],[2,3],[7,2]])B.push(64*x+8*mul(x,a)+mul(x,b));
const set=new Set([0,...B]),outside=Array.from({length:511},(_,i)=>i+1).filter(x=>!set.has(x));
const T=Array.from({length:8},(_,a)=>Array.from({length:8},(_,b)=>tr(mul(a,b))));
const C=Array(512).fill(0n);let off=0;
for(let u=1;u<8;u++)for(let v=1;v<8;v++)for(let w=1;w<8;w++){for(let p=0;p<512;p++){const b=T[u][p>>6]|T[v][(p>>3)&7]<<1|T[w][p&7]<<2;C[p]|=1n<<BigInt(off+b);}off+=8;}
const full=(1n<<2744n)-1n, count=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
const old=B.reduce((m,p)=>m|C[p],0n), U=full^old;
const unique=B.map(x=>full^(C[0]|B.reduce((m,p)=>x===p?m:m|C[p],0n)));
if(count(U)!==28||U&~C[0]||unique.some(x=>count(x)!==19))throw Error("base");
if(outside.some(p=>count(C[p]&U)>12)||outside.some(p=>unique.some(b=>count(b&C[p])>11)))throw Error("one or two exchanges");
const long=outside.filter(p=>count(C[p]&U)>6), L=new Set(long);
if(long.length!==21)throw Error("long");
function excludes(add){const C1=add.reduce((m,p)=>m|C[p],0n);return unique.filter(x=>(x&~C1)===0n).length<3;}
let withOrigin=0,noOrigin=0;
for(let i=0;i<outside.length;i++)for(let j=i+1;j<outside.length;j++){withOrigin++;if(!excludes([0,outside[i],outside[j]]))throw Error("origin candidate");}
for(let i=0;i<long.length;i++)for(let j=i+1;j<long.length;j++)for(const u of outside){
 if(u===long[i]||u===long[j]||(L.has(u)&&u<long[j]))continue;
 if(((C[long[i]]|C[long[j]]|C[u])&U)!==U)continue;
 noOrigin++;if(!excludes([long[i],long[j],u]))throw Error("nonorigin candidate");
}
console.log(JSON.stringify({withOrigin,noOrigin,minimumExchanges:4}));

