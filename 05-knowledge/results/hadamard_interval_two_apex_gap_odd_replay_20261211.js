const mod=(a,q)=>(a%q+q)%q;
let seed=725315,checked=0,star=0,common=0,cycles=0;
const r=q=>(seed=(Math.imul(seed,1664525)+1013904223)>>>0)%q;
function empty(n){return Array.from({length:n},()=>Array(n).fill(0));}
function color(q,A){
  const n=A.length,x=[0];
  function rec(j){
    if(j===n)return true;
    for(let c=0;c<q;c++)if(x.every((a,i)=>A[i][j]===null||mod(c-a-A[i][j],q))){
      x.push(c);if(rec(j+1))return true;x.pop();
    }
    return false;
  }
  return rec(1);
}
function test(q,h,d,tag){
  const A=empty(q+2);
  for(let i=0;i<q;i++){
    for(let j=i+1;j<q;j++)A[i][j]=h[i][j];
    A[i][q]=d[i];
  }
  A[q][q+1]=null;
  for(let i=0;i<q;i++)A[i][q+1]=0;
  let nA=0,nB=0;
  for(let i=0;i<q;i++)for(let j=i+1;j<q;j++){nB+=h[i][j]!==0;nA+=mod(h[i][j]-d[i]+d[j],q)!==0;}
  if(!nA||!nB)return;
  if(!color(q,A))throw Error(JSON.stringify({q,tag,h,d}));
  checked++;if(tag==="star")star++;if(tag==="common")common++;
}
for(const q of [5,7,11]){
 for(let z=0;z<1300;z++){
   const h=empty(q),d=Array.from({length:q},()=>r(q)),at=r(q);
   for(let i=0;i<q;i++)for(let j=i+1;j<q;j++)if(i===at||j===at)h[i][j]=r(q);
   test(q,h,d,"star");
   for(let i=0;i<q;i++)for(let j=i+1;j<q;j++)h[i][j]=r(q);
   test(q,h,d,"random");
 }
 for(let z=0;z<250;z++){
   const h=empty(q);
   for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)h[i][j]=1+r(q-1);
   test(q,h,Array(q).fill(0),"common");
 }
 for(let z=0;z<80;z++){
   const n=q+3,A=empty(n);
   for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)A[i][j]= (j===i+1 || i===0&&j===n-1)?null:r(q);
   if(!color(q,A))throw Error("complement cycle");cycles++;
 }
}
console.log({checked,star,common,cycles});