"use strict";
const ck=(x,m)=>{if(!x)throw Error(m)},R=n=>Array.from({length:n},(_,i)=>i),mod=(a,n)=>(a%n+n)%n;
const K=R(6),F=R(5),I=K.join(""),mul=(a,b)=>b.map(x=>a[x]),key=a=>a.join("");
const div=(a,b)=>F.find(x=>mod(x*b-a,5)===0);
const P=new Map();
for(const a of F)for(const b of F)for(const c of F)for(const d of F)if(mod(a*d-b*c,5)===1){
 const g=K.map(x=>x===5?(c?div(a,c):5):(mod(c*x+d,5)?div(a*x+b,c*x+d):5));
 P.set(key(g),g);
}
const T=[...P.values()].filter(g=>key(g)!==I&&key(mul(g,g))===I);
const packets=new Map();
for(const a of T){const S=T.filter(b=>key(mul(a,b))===key(mul(b,a)));ck(S.length===3,"unique packet");packets.set(S.map(key).sort().join("|"),S);}
const all=[...packets.values()];
ck(P.size===60&&T.length===15&&all.length===5,"PSL2(5)");
const fixed=t=>K.filter(x=>t[x]===x);
ck(new Set(T.map(t=>fixed(t).join())).size===15&&T.every(t=>fixed(t).length===2),"edge labels");
ck(all.every(S=>new Set(S.flatMap(fixed)).size===6),"one-factors");
function ss(p){
 const M=x=>mod(x,p),sq=new Set(R(p).map(i=>M(i*i)));let d=2;while(sq.has(d))d++;
 const E=(a,b)=>M(a)+M(b)*p,ar=x=>x%p,br=x=>Math.floor(x/p);
 const add=(x,y)=>E(ar(x)+ar(y),br(x)+br(y)),neg=x=>E(-ar(x),-br(x)),
 mul=(x,y)=>E(ar(x)*ar(y)+d*br(x)*br(y),ar(x)*br(y)+br(x)*ar(y));
 function pow(x,n){let out=1;for(;n;n>>=1,x=mul(x,x))if(n&1)out=mul(out,x);return out}
 let b=1n,L=[],m=(p-1)/2;for(let i=0;i<=m;i++){L.push(Number(b*b%BigInt(p)));b=b*BigInt(m-i)/BigInt(i+1);}
 let J=new Set(),N=0;
 for(let x=0;x<p*p;x++){let h=0;for(let i=m;i>=0;i--)h=add(mul(x,h),L[i]);if(h)continue;N++;
  J.add(mul(mul(M(256),pow(add(add(mul(x,x),neg(x)),1),3)),pow(mul(pow(x,2),pow(add(1,neg(x)),2)),p*p-2)));
 }
 ck(N===m,"all Legendre roots");
 const non=[...J].filter(x=>x>=p);
 return {d,rational:[...J].filter(x=>x<p).sort((a,b)=>a-b),non:non.map(x=>[ar(x),br(x)]),poly:non.length===2?[neg(add(...non)),mul(...non)]:null};
}
function points(p){let n=1;for(const x of R(p))for(const y of R(p))n+=Number(mod(y*y+y-x*x*x+x*x+10*x+20,p)===0);return n;}
const h89=ss(89),h23=ss(23),h11=ss(11);
ck(h89.poly.join()==="26,56"&&h23.non.length===0&&h11.non.length===0,"Ogg certificates");
ck(points(89)===75&&points(23)===25&&2**11===23*89+1,"counts and shared clock");
console.log({oneFactors:all.map(S=>S.map(fixed)),h11,h23,h89,points89:points(89),points23:points(23)});
