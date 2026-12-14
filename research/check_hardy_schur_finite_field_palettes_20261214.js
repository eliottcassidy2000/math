"use strict";
// Node.js, no dependencies. Coefficient encodings use base p.
const cases = [
 [7,[1]], [7,[1,1]], [7,[2,0,0]], 
 [23,[1]], [23,[1,1]], [13,[1,1]], [3,[2,0]], [5,[2,0]], [2,[1,1]]
];
function board(p,t) {
 const n=t.length, q=p**n,P=Array.from({length:n},(_,i)=>p**i);
 const digits=a=>P.map(d=>Math.floor(a/d)%p), pack=a=>a.reduce((z,c,i)=>z+((c%p+p)%p)*P[i],0);
 const add=(a,b)=>{const A=digits(a),B=digits(b);return pack(A.map((x,i)=>x+B[i]));};
 function mul(a,b) {
  const A=digits(a),B=digits(b),C=Array(2*n-1).fill(0);
  for(let i=0;i<n;i++)for(let j=0;j<n;j++)C[i+j]=(C[i+j]+A[i]*B[j])%p;
  for(let k=2*n-2;k>=n;k--)for(let j=0;j<n;j++)C[k-n+j]=(C[k-n+j]+C[k]*t[j])%p;
  return pack(C.slice(0,n));
 }
 function pow(a,n) {let b=1;for(;n;n=Math.floor(n/2),a=mul(a,a))if(n%2)b=mul(a,b);return b;}
 const two=p===2?1:2;
 let h=1;while(h<=q&&pow(two,h)!==1)h++;
 const orb=new Int32Array(q).fill(-1), reps=[];
 for(let a=1;a<q;a++)if(orb[a]<0){let u=a;do{if(u===0||orb[u]>=0)throw Error("invalid orbit");orb[u]=reps.length;u=mul(u,two);}while(u!==a);reps.push(a);}
 const r=reps.length;if(r*h!==q-1)throw Error("size");
 if(r%3)return {p,n,h,r,obstruction:r%3};
 const w=Array.from({length:q-2},(_,i)=>i+2).find(a=>pow(a,(q-1)/3)!==1);
 const root=pow(w,(q-1)/3); if(pow(root,3)!==1)throw Error("not a field");
 const xs=Array.from({length:q-2},(_,i)=>i+1).filter(a=>pow(a,(q-1)/3)===root&&pow(add(1,a),(q-1)/3)===mul(root,root));
 const x=xs[0];if(!x)throw Error("no seed");
 const seen=new Set();
 for(let a of reps)if(pow(a,(q-1)/3)===1)
  for(let u of [a,mul(a,x),mul(a,add(1,x))]){
   if(seen.has(orb[u]))throw Error("overlap");
   seen.add(orb[u]);
  }
 if(seen.size!==r)throw Error("missing");

 let ellipticPoints=3;
 const cubes=new Int32Array(q);
 for(let u=0;u<q;u++) cubes[pow(u,3)]++;
 for(let y=0;y<q;y++)ellipticPoints+=cubes[y]*cubes[add(1,mul(p-1,y))];
 if(ellipticPoints!==9*xs.length)throw Error("elliptic point identity");
 let fibRank=null,goldenTriples=null;
 if(n===2&&t[0]===1&&t[1]===1){
  let a=0,b=1,j=0; do{[a,b]=[b,(a+b)%p];j++;}while(a&&j<=q);
  fibRank=j;
  if(j===p+1 && j%3===0 && p!==2){
   const covered=new Set(), scalars=reps.filter(u=>u<p);let used=0;
   for(let k=0;k<j;k+=3)for(let s of scalars){
    const A=mul(s,pow(p,k)), B=mul(s,pow(p,k+1)), C=mul(s,pow(p,k+2));
    if(add(A,B)!==C)throw Error("golden relation");
    for(let u of [A,B,C]){if(covered.has(orb[u]))throw Error("golden overlap");covered.add(orb[u]);}
    used++;
   }
   if(covered.size!==r)throw Error("golden rail incomplete");goldenTriples=used;
  }
 }
 return {p,n,h,r,transversals:xs.length,seed:x,triples:r/3,fibRank,goldenTriples,ellipticPoints};
}
for(const [p,t] of cases)console.log(JSON.stringify(board(p,t)));
