const assert=require('node:assert/strict');
const seq=n=>Array.from({length:n},(_,i)=>i);
const parity=x=>x.toString(2).replace(/0/g,'').length%2;
function flatParts(A){
 if(!A.length)return [[]];
 const [a,...tail]=A,out=[];
 for(let i=0;i<tail.length;i++)for(let j=i+1;j<tail.length;j++){
  const b=tail[i],c=tail[j],d=a^b^c;
  if(d<=c||!tail.includes(d))continue;
  for(const P of flatParts(tail.filter(x=>x!==b&&x!==c&&x!==d)))out.push([[a,b,c,d],...P]);
 }
 return out;
}
function peel(P){
 if(P.length<=1)return true;
 let W=[0];for(const [a,b,c] of P)for(const v of [a^b,a^c])if(!W.includes(v))W=W.concat(W.map(x=>x^v));
 const S=new Map();
 for(const V of P){
   const k=Math.min(...W.map(x=>x^V[0]));
   S.set(k,[...(S.get(k)||[]),V]);
 }
 return S.size>1&&[...S.values()].every(peel);
}
function actual(A,n){
 const z=new Set(A),memo=new Map();
 function go(V){
  const T=V.filter(v=>z.has(v));if(!T.length||T.length===V.length)return true;
  if(V.length<=4||T.length%4)return false;
  const code=V.join(',');if(memo.has(code))return memo.get(code);const seen=new Set();
  for(let q=1;q<1<<n;q++){
   let L=[],R=[];for(const v of V)(parity(v&q)?R:L).push(v);
   if(!L.length||!R.length||L[0]!==V[0])continue;
   const k=L.join(',');if(seen.has(k))continue;seen.add(k);
   if(go(L)&&go(R)){memo.set(code,true);return true;}
  }
  memo.set(code,false);return false;
 }
 return go(seq(1<<n));
}
function mom(A,n){return seq(n).flatMap(i=>seq(n).map(j=>A.reduce((s,v)=>s^(((v>>i)&1)&((v>>j)&1)),0))).join('');}
const P=[[0,1,2,3],[16,20,24,28],[5,21,37,53]],bad=P.flat(),good=P.slice(0,2).flat().concat(P[2].map(x=>x^64));
assert.equal(mom(bad,7),mom(good,7));
assert.equal(flatParts(bad).some(peel),false);assert.equal(flatParts(good).some(peel),true);
assert.equal(actual(bad,7),false);assert.equal(actual(good,7),true);
let seed=1547,checks=0;
function rand(){return (seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>16;}
for(const n of [4,5,6])for(const k of [4,8,12])for(let i=0;i<30;i++){
 const R=seq(1<<n);for(let j=R.length-1;j>0;j--){let m=rand()%(j+1);[R[j],R[m]]=[R[m],R[j]];}
 const A=R.slice(0,k).sort((a,b)=>a-b);assert.equal(flatParts(A).some(peel),actual(A,n));checks++;
}
console.log({checks,matchedMomentPair:[bad,good]});
