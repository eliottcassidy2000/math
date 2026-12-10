// Exact finite replay of the Pollock sitewise-twist quotient and support.
"use strict";
const assert=(ok,msg)=>{if(!ok)throw new Error(msg);};
const bit=(b,i)=>(b>>>i)&1;
const parity=x=>{let y=0;while(x){y^=1;x&=x-1;}return y;};
const count=x=>{let y=0;while(x){y++;x&=x-1;}return y;};
const synd=(rows,b)=>rows.reduce((s,e,j)=>s|(parity(b&e)<<j),0);
function make(n,mask){
  const s=Array.from({length:n},(_,i)=>i).filter(i=>bit(mask,i));
  const index=new Map(s.map((x,j)=>[x,j])), q=[],h=[];
  for(const i of s){
    let e=0;
    for(let j=i+2;j<n&&index.has(j-1);j+=2){
      e|=1<<index.get(j-1);
      if(index.has(j)){
        q.push(e);h.push(e^(1<<index.get(i))^(1<<index.get(j)));break;
      }
    }
  }
  return {s,q,h};
}
const w=[[6,3,0,-3],[4,-2],[-2,1],[0]];
for(let d=0;d<2;d++){
  const a=w[d],b=w[2+(d^1)], overlap=a.filter(k=>b.includes(k));
  assert(overlap.length===1&&overlap[0]===(d?-2:0),"ambiguous alphabet");
  assert(!a.concat(b).some(k=>w[d^1].concat(w[2+d]).includes(k)),"D is exact");
}
let hiddenCases=0,projectionCases=0, masks=0;
for(let n=0;n<=7;n++){
 for(let mask=0;mask<(1<<n);mask++){
  const {s,q,h}=make(n,mask),m=s.length,R=q.length,z=1<<m;
  assert(R<=Math.max(0,m-2),"maximum rank");
  masks++;
  if(n<=6){
   for(let twist=0;twist<z;twist++){
    const Q=synd(q,twist),actual=new Set();
    for(let x=0;x<(1<<(n+2));x++){
     let u=0,v=0;
     s.forEach((i,k)=>{
       u|=bit(x,i+1)<<k;
       v|=(bit(x,i)^bit(x,i+2)^bit(twist,k))<<k;
     });
     actual.add(u|(v<<m));
     assert((synd(h,u)^synd(q,u^v))===Q,"hidden parity quotient");
     hiddenCases++;
    }
    assert(actual.size===(1<<(2*m-R)),"quotient support size");
   }
  }
  for(let a=0;a<z;a++){
    const moves=new Set();
    for(let e=a;;e=(e-1)&a){moves.add(synd(h,e));if(!e)break;}
    for(let u=0;u<z;u++)if(!(u&a)){
      const direct=new Set(Array.from({length:z},(_,e)=>e)
          .filter(e=>(e&(~a))===u).map(e=>synd(h,e)));
      const translated=new Set([...moves].map(v=>v^synd(h,u)));
      assert(direct.size===translated.size&&[...direct].every(v=>translated.has(v)),
             "projected support");
      projectionCases++;
    }
  }
 }
}
let rankCensuses=0;
for(let n=0;n<=13;n++){
 const hist=Array(n+1).fill(0);
 for(let mask=0;mask<(1<<n);mask++)hist[count(mask)]+=make(n,mask).q.length;
 const binom=(n,k)=>{if(k<0||k>n)return 0;let b=1;for(let j=1;j<=k;j++)b=b*(n-j+1)/j;return Math.round(b);};
 hist.forEach((v,j)=>{
   let predicted=0;
   for(let ell=1;2*ell<n;ell++)predicted+=(n-2*ell)*binom(n-2*ell-1,j-ell-2);
   assert(v===predicted,"Bernoulli rank coefficient");
   rankCensuses++;
 });
}
console.log(JSON.stringify({masks,hiddenCases,projectionCases,rankCensuses}));

// Check the one-check support masses at ell=1,2,3 by literal latent enumeration.
const cases=[];
for(let ell=1;ell<=3;ell++){
  const n=2*ell+1;
  const mask=1|(1<<(n-1))|Array.from({length:ell},(_,k)=>1<<(2*k+1)).reduce((a,b)=>a|b,0);
  const {s,q}=make(n,mask), numer=[];
  for(let b=0;b<2;b++){
    let total=0n;
    for(let x=0;x<(1<<(n+2));x++){
      let weight=1n;
      for(const i of s){
        const u=bit(x,i+1),v=bit(x,i)^bit(x,i+2)^(b&&i===1?1:0);
        weight*=BigInt([7,3,6,0][2*u+v]);
      }
      total+=weight;
    }
    const denom=(1n<<BigInt(n+2))*9n**BigInt(ell+2);
    const den2=81n*18n**BigInt(ell), den1=9n**BigInt(ell+2);
    assert(total*den1*den2===denom*(4n**BigInt(ell+2)*den2+
           (b?-1n:1n)*5n**BigInt(ell)*den1),"one-check exact visible mass");
    numer.push(Number(total)/Number(denom));
  }
  cases.push({ell,mass:numer});
}
console.log(JSON.stringify(cases));
