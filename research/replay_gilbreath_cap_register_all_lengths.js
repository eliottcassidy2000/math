"use strict";
function capGraph(C){
 const size=C+1,full=(1<<size)-1, powers=Array.from({length:size},(_,i)=>size**i);
 const enc=t=>t.reduce((s,x,i)=>s+x*powers[i],0),dec=z=>powers.map(p=>Math.floor(z/p)%size),I=enc(powers.map((_,j)=>j));
 const caps=[];for(let z=0;z<size**size;z++){const c=dec(z);if(c.every((v,i)=>v>=i))caps.push(z);}
 const Q=[],mp=new Map(),start=[];
 const key=(c,seen,ws)=>c+";"+seen+";"+ws.join();
 function add(c,seen,ws){const t=key(c,seen,ws);if(!mp.has(t)){mp.set(t,Q.length);Q.push({c,seen,ws,next:[]});}return mp.get(t);}
 const bits=(t,c)=>t.reduce((s,v,i)=>s|(+(v===c[i])<<i),0);
 function sub(mask,fn){for(let j=mask;;j=(j-1)&mask){fn(j);if(j===0)return;}}
 for(const c of caps)sub(bits(dec(I),dec(c)),m=>start.push(add(c,m,[I])));
 for(let j=0;j<Q.length;j++){
  const {c,seen,ws,next}=Q[j],cc=dec(c),map=new Map();
  for(const w of ws)for(let a=0;a<=C;a++){
   const T=dec(w).map(x=>Math.abs(x-a)),exact=bits(T,cc);
   if(T.some((x,i)=>x>cc[i])||(exact&seen))continue;
   sub(exact,m=>{if(!map.has(m))map.set(m,new Set());map.get(m).add(enc(T));});
  }
  for(const [m,S] of map)next.push(add(c,seen|m,[...S].sort((a,b)=>a-b)));
 }
 const f=Q.map(o=>o.seen===full?BigInt(o.ws.length):0n);
 const Mul=t=>Q.map(o=>o.next.reduce((s,j)=>s+t[j],0n));
 const read=t=>start.reduce((s,j)=>s+t[j],0n);
 return {f,Mul,read,Q,start};
}
const check=(x)=>{if(!x)throw Error("census replay");};
const cases=[
 [1,1,2,12,[2,2],[1]],
 [2,4,4,123,[55,56,33,7],[1,3,9,24]],
 [3,6,5,1454,[1155,1189,783,283,42],[1,4,16,60,190,504]],
 [4,9,6,20670,[45229,37027,21324,8183,1895,203],[1,5,25,119,475,1571,4398,10670,23035]]
];
for(const [c,base,k,states,coeff,prefix] of cases){
 const {f,Mul,read,Q}=capGraph(c);
 check(Q.length===states);
 let d=f;
 for(let j=0;j<k;j++){const u=Mul(d);d=u.map((v,i)=>v-d[i]);}
 for(let j=0;j<base;j++)d=Mul(d);
 check(d.every(x=>x===0n));
 let t=f, v=[];
 for(let n=0;n<base+k;n++){
  const B=read(t);if(n<base)check(B===BigInt(prefix[n]));else v.push(B);
  if(n<=5){
    const E=new Set(),word=[];
    function recurse(){
      if(word.length===n){
        let s=[];
        for(let x=0;x<=c;x++){let y=x,m=x,j=0;for(let i=0;i<n;i++){y=Math.abs(y-word[i]);if(y>=m)m=y,j=i+1;}s.push(y,m,j);}
        E.add(s.join());return;
      }
      for(let a=0;a<=c;a++){word.push(a);recurse();word.pop();}
    }
    recurse();check(B===BigInt(E.size));
  }
  t=Mul(t);
 }
 for(const a of coeff){check(v[0]===BigInt(a));v=v.slice(1).map((x,j)=>x-v[j]);}
}
