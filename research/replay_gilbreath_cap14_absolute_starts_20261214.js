// Run: node replay_gilbreath_cap14_absolute_starts_20261214.js
const P=[];
for(let p=2;p<=1100;p++) if(!P.some(q=>q*q<=p&&p%q===0))P.push(p);
const base=P.filter(p=>p<=53), tests=P.filter(p=>67<=p&&p<=241);
const primes=new Set(P), mod=(a,p)=>((a%p)+p)%p;
const inv=(a,p)=>{for(let x=1;x<p;x++)if(a*x%p===1)return x;throw Error("inverse")};
const mul=(xs)=>xs.reduce((a,b)=>a*BigInt(b),1n);
const W=mul(base), B59=10n**23n, B60=10n**24n;

function shapes(){
 const ps=P.filter(p=>3<=p&&p<=89), full=ps.map(p=>(1n<<BigInt(p))-1n);
 const bits=ps.map(p=>Array.from({length:p},(_,i)=>1n<<BigInt(i)));
 const mask=ps.map(()=>1n), word=[0], count=[], out={59:[],60:[]};
 let nodes=0;
 function go(s,last){
  nodes++; const n=word.length;count[n]=(count[n]??0)+1;if(out[n])out[n].push(word.slice());
  if(n>=89)return;
  outer:for(let d=2;d<=14;d+=2){if(last!==null&&Math.abs(d-last)%3!==2)continue;const a=s+d,undo=[];
   for(let j=0;j<ps.length;j++){
    const u=mask[j]|bits[j][a%ps[j]];
    if(u===full[j]){for(let [k,v] of undo)mask[k]=v;continue outer;}
    if(u!==mask[j]){undo.push([j,mask[j]]);mask[j]=u;}
   }
   word.push(a);go(a,d);word.pop();for(let [j,v] of undo)mask[j]=v;
  }
 }
 go(0,null);
 if(nodes!==3051626||out[59].length!==18||out[60].length!==2||count.length!==61)throw Error("shape census");
 return out;
}
function audit(U,B){
 const adj=p=>Uint8Array.from({length:p},(_,r)=>U.every(d=>(r+d)%p!==0)?1:0);
 let M=1n, rails=[0n];
 for(const p of base){const b=BigInt(p),a=adj(p),j=inv(Number(M%b),p),R=[];
  let ends=[];for(let k=0;k<p;k++)if(a[k])ends.push(k);
  for(const x of rails){const u=Number(x%b);for(const v of ends)R.push(x+M*BigInt(mod((v-u)*j,p)));}
  rails=R;M*=b;
 }
 if(M!==W)throw Error("base modulus");
 const offsets=p=>{let g=adj(p),iv=inv(Number(M%BigInt(p)),p),A=Array.from({length:p},(_,i)=>i).filter(i=>g[i]);
   return Array.from({length:p},(_,r)=>A.map(x=>mod((x-r)*iv,p)));};
 const A=offsets(59),D=offsets(61),j0=inv(59,61), cache=new Array(3599);
 const fast=tests.slice(0,4), fastm=fast.map(p=>Number(M%BigInt(p))), masks=tests.map(adj), big=tests.map(p=>BigInt(p));
 const last=Number(B/M), count=tests.map(()=>0), first=tests.map(()=>null), live=[];
 for(const x of rails){
  let u=Number(x%59n),v=Number(x%61n),k=u*61+v, opts=cache[k];
  if(!opts){opts=[];for(const a of A[u])for(const b of D[v])opts.push(a+59*mod((b-a)*j0,61));cache[k]=opts;}
  const rr=fast.map(p=>Number(x%BigInt(p)));
  for(let t0 of opts)for(let t=t0;t<=last;t+=3599){
   if(!masks[0][(rr[0]+fastm[0]*t)%fast[0]]||!masks[1][(rr[1]+fastm[1]*t)%fast[1]]||
      !masks[2][(rr[2]+fastm[2]*t)%fast[2]]||!masks[3][(rr[3]+fastm[3]*t)%fast[3]])continue;
   const n=x+M*BigInt(t);
   if(n<=241n||n>B)continue;
   let j=3;
   for(;j<tests.length;j++){
    if(j>3&&!masks[j][Number(n%big[j])])break;
    count[j]++;if(first[j]===null||n<first[j])first[j]=n;
   }
   if(j===tests.length)live.push(n.toString());
  }
 }
 return {span:U.at(-1),count:Object.fromEntries([79,83,101,127,163,211,227,241].map(p=>[p,count[tests.indexOf(p)]])),live};
}
for (let j=0;P[j]<=241;j++){
 let k=j+1,old=null;
 for(;P[k];k++){let d=P[k]-P[k-1];if(d>14||(old!==null&&Math.abs(d-old)%3!==2))break;old=d;}
 if(k-j>8)throw Error("small start");
}
const S=shapes(), A=S[60].map(s=>audit(s,B60)), B=S[59].map(s=>audit(s,B59));
if(A[0].count[79]!==1436270 || A[1].count[79]!==1437375 || A[0].live.length!==0 ||
   A[1].live.join()!=="947426274774580327008787" ||
   B.reduce((c,x)=>c+x.count[83],0)!==959877 || B.some(x=>x.live.length))throw Error("address census");
if((BigInt(A[1].live[0])+256n)!==317n*2988726418847256552079n||
   !S[60][1].includes(256))throw Error("factor certificate");
console.log({extremal:A,near:B});
