'use strict';
const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
const bit=i=>1n<<BigInt(i);
function mult(a,b){let z=0;for(let i=0;i<3;i++){if(b>>i&1)z^=a;a<<=1;if(a&8)a^=11;}return z;}
let trusted=0n;for(let x=0;x<8;x++)trusted|=bit(8*x+mult(mult(x,x),x));
const f=[0xf0,0xcc,0xaa,0xff],basis=[];
for(let i=0;i<4;i++)for(let j=0;j<4;j++){let z=0n;for(let x=0;x<8;x++)for(let y=0;y<8;y++)if((f[i]>>x&1)&&(f[j]>>y&1))z|=bit(8*x+y);basis.push(z);}
const W={24:[],28:[],32:[]};let w=0n;
for(let j=1;j<65536;j++){w^=basis[31-Math.clz32(j&-j)];if(w&trusted)continue;const z=pop(w);if(!W[z])throw Error("unexpected weight");W[z].push(w);}
if(Object.values(W).map(x=>x.length).join()!=="84,80,91")throw Error("enumerator");
const slots=Array.from({length:64},(_,i)=>i).filter(i=>(trusted&bit(i))===0n);
function find(k,L){
 const hit=slots.map(i=>L.reduce((z,w,j)=>z|((w&bit(i))?bit(j):0n),0n)),suffix=Array(hit.length+1).fill(0n);
 for(let i=hit.length-1;i>=0;i--)suffix[i]=suffix[i+1]|hit[i];
 const full=(1n<<BigInt(L.length))-1n;
 function rec(l,k,missing){
  if(!missing)return [];
  if(!k||(missing&suffix[l])!==missing)return;
  for(let i=l;i<hit.length;i++){const m=missing&~hit[i];if(m===missing)continue;const z=rec(i+1,k-1,m);if(z)return [slots[i],...z];}
 }
 return rec(0,k,full);
}
const a=find(5,W[24]),b=find(6,W[24].concat(W[28]));
if(find(4,W[24])||!a||find(5,W[24].concat(W[28]))||!b)throw Error("threshold");
let chosen=0n,T=Object.values(W).flat(),last=[];
for(const i of slots){const next=T.filter(w=>!(w&bit(i)));if(next.length<T.length){T=next;chosen|=bit(i);last.push(i);}}
if(T.length||last.length!==8)throw Error("full rank");
console.log(JSON.stringify({weights:Object.values(W).map(x=>x.length),a,b,last}));

