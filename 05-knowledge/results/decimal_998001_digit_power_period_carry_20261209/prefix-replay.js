"use strict";
const ok=(x,s)=>{if(!x)throw Error(s);};
function C(n){let z=0;while(n){z+=(n%10)**3;n=Math.floor(n/10);}return z;}
const cache=new Map();
function basin(x){
 const L=[],M=new Map;while(!M.has(x)){if(cache.has(x)){const v=cache.get(x);L.forEach(w=>cache.set(w,v));return v;}M.set(x,L.length);L.push(x);x=C(x);}
 const v=Math.min(...L.slice(M.get(x)));L.forEach(w=>cache.set(w,v));return v;
}
function scan(B,r,budget){
 const M=B-1n,Z=M**BigInt(r);let R=1n,W=0,seen={},freq={};
 for(let i=1;i<=budget;i++){
  const d=Number(B*R/Z);R=B*R%Z;W+=C(d);if(!W)continue;
  const v=basin(W);if(!seen[v])seen[v]=[i,d,W];freq[v]=(freq[v]??0)+1;
 }
 return {seen,freq,W};
}
const S=scan(1000n,2,999),T=scan(1000n,3,46),K=scan(10000n,3,66);
ok(Object.keys(S.seen).length===7&&!S.seen[371]&&!S.seen[407],"square prefix rail");
ok(Object.keys(T.seen).length===9&&T.seen[160].join()==="46,991,18073","single carry witness");
ok(Object.keys(K.seen).length===9&&K.seen[160].join()==="66,2080,28444","large width");
ok(basin(18072)===153&&basin(18073)===160,"one-unit selection");
ok(Object.keys(scan(10n,3,81).seen).length===7&&Object.keys(scan(100n,3,88).seen).length===9,"small widths");
console.log({squareFirsts:S.seen,cubeFirsts:T.seen,wideFirsts:K.seen});
