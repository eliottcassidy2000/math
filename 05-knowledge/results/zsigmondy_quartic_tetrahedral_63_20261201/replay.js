// node replay.js: reciprocity, fourth-power lifts, and the four-site determinant.
const assert=(x,m="check failed")=>{if(!x)throw Error(m)};
const mod=(x,n)=>(x%n+n)%n;
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const prime=n=>n>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(n))-1)},(_,i)=>i+2).every(i=>n%i);
const perm=function* (s){if(!s.length){yield [];return;}for(let i=0;i<s.length;i++)for(const p of perm(s.filter((_,j)=>i!==j)))yield [s[i],...p];};
const pp=[...perm([0,1,2,3])],ij=[],id=Array.from({length:4},()=>[]);let pos=0;
for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){id[i][j]=id[j][i]=pos++;ij.push([i,j]);}
const sign=(mask,i,j)=>(((mask>>id[i][j])&1)?1:-1)*(i<j?1:-1);
const canon=(m,b)=>Math.min(...pp.map(p=>{
 let z=0,y=0;for(let k=0;k<6;k++){const [i,j]=ij[k];if(sign(m,p[i],p[j])===1)z|=1<<k;}
 for(let i=0;i<4;i++)if(b>>p[i]&1)y|=1<<i;
 return z+64*y;
}));
let classes=new Set(), hist={};
for(let m=0;m<64;m++){
 const S=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>i===j?0:sign(m,i,j)));
 const pf=S[0][1]*S[2][3]-S[0][2]*S[1][3]+S[0][3]*S[1][2];
 let tri=0;for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)for(let k=j+1;k<4;k++)if(S[i][j]===S[j][k]&&S[j][k]===S[k][i])tri++;
 assert((pf*pf===9)===(tri===1));
 const path=pp.filter(p=>p.slice(1).every((j,k)=>S[p[k]][j]===1)).length;
 assert(path===1+2*tri);
 for(let b=0;b<16;b++){
  const D=Array.from({length:4},(_,i)=>b>>i&1?-1:1);
  const S1=S.map((row,i)=>row.map((v,j)=>i===j?D[i]:v));
  const det=pp.reduce((z,p)=>z+S1.reduce((u,r,i)=>u*r[p[i]],1)*(-1)**ij.filter(([i,j])=>p[i]>p[j]).length,0);
  const c=b===0||b===15;
  assert(det===(pf*pf===9?(c?16:8):c?8:0));
  const k=canon(m,b);classes.add(k);
  (hist[k]??=[path,det]);assert(hist[k][0]===path&&hist[k][1]===det);
 }
}
assert(classes.size===48);
function rec(a,p){a=mod(a,p);return Array.from({length:(p-1)/2},(_,i)=>(i+1)**2%p).includes(a);}
const primes=Array.from({length:350},(_,i)=>4*i+3).filter(prime),seen=new Map();
let threshold;
const prefix=[];
for(let l=3;l<primes.length&&!threshold;l++){for(let i=0;i<l;i++)for(let j=i+1;j<l;j++)for(let k=j+1;k<l;k++){
 const p=[primes[i],primes[j],primes[k],primes[l]];
 let m=0,b=0;
 for(let u=0;u<4;u++)if(p[u]%8===3)b|=1<<u;
 for(let e=0;e<6;e++){let [u,v]=ij[e];if(rec(p[u],p[v]))m|=1<<e;}
 const c=canon(m,b);if(!seen.has(c))seen.set(c,p);
 if(seen.size===48)threshold=primes[l];
}
prefix.push([primes[l],seen.size]);
}
assert(threshold===79&&seen.get(502).join()==="11,19,67,79"); console.log("prefix coverage",prefix);console.log("all 48 marked four-site classes by prime",threshold,"of",primes.indexOf(threshold)+1,"in the 3 mod 4 sequence");
for(let k=1;k<=4;k++){
 const n=7*3**k,m=3**k; const fourth=new Set();
 for(let x=1;x<n;x++)if(gcd(x,n)===1)fourth.add(x**4%n);
 assert(fourth.size===3**k);
 for(let d=0;d<n;d++)assert(fourth.has(d)===(d%3===1&&[1,2,4].includes(d%7)));
 function crt(a,b){let x=b;while(x%7!==a)x+=m;return x;}
 const used=new Set();
 for(let a=0;a<7;a++)for(let t=0;t<m/3;t++){
  const l=[crt(a,3*t),crt((a+1)%7,3*t+1),crt((a+3)%7,3*t+2)];
  for(let i=0;i<3;i++)assert(fourth.has(mod(l[(i+1)%3]-l[i],n))&&!used.has(l[i])),used.add(l[i]);
 }
 assert(used.size===n);
}
for(let a=2;a<=1000;a++){
 let n=a*a-a+1,c=0;
 if(n%3===0){assert(n%9!==0&&a%3===2);n/=3;}
 for(let q=2;n>1;q++)if(n%q===0){
  assert(prime(q)&&q!==3);
  const m=a%q;
  assert(m!==1&&mod(m*m,q)!==1&&mod(m*m*m,q)!==1&&mod((m*m*m)%q*((m*m*m)%q),q)===1);
  c++;while(n%q===0)n/=q;
 }
 assert((c===0)===(a===2));
}
console.log("prime-3 fourth-power blowups, complete triangle partitions, and exponent-six arithmetic passed");

// Opposite-edge masks as three unlabelled complex/F_4 coordinate pairs.
const pairs=[[0,5],[1,4],[2,3]];  // order 01,02,03,12,13,23
const G=(x)=>x===1?2:x===2?3:x===3?1:0; // multiplication by omega in (omega,omega^2)
const spreads=[];
for(let u=0;u<4;u++){
 function mult(x){
  let y=0;
  for(const e of pairs){
   const p=ij[e[0]].includes(u)?e:e.slice().reverse();
   const t=G((x>>p[0]&1)+2*(x>>p[1]&1));
   y|=(t&1)<<p[0];y|=(t>>1)<<p[1];
  }
  return y;
 }
 const D=new Set();
 for(let i=1;i<64;i++)D.add([i,mult(i),mult(mult(i))].sort((x,y)=>x-y).join());
 assert(D.size===21);
 spreads.push(D);
}
const union=new Map();
for(const a of spreads)for(const z of a)union.set(z,(union.get(z)??0)+1);
const h={};for(const z of union.values())h[z]=(h[z]??0)+1;
assert(union.size===57&&h[4]===3&&h[2]===18&&h[1]===36);
for(let u=0;u<4;u++)for(let v=u+1;v<4;v++)assert([...spreads[u]].filter(x=>spreads[v].has(x)).length===6);
let bDeg={}; for(let x=1;x<64;x++){
 const d=[...union.keys()].filter(L=>L.split(",").map(Number).includes(x)).length;
 bDeg[d]=(bDeg[d]??0)+1;
}
assert(bDeg[1]===9&&bDeg[2]===27&&bDeg[4]===27);
console.log("four spreads: 57 distinct triples, multiplicities",h,"mask degrees",bDeg);

// Field witness with primitive polynomial z^6+z+1.
function fmul(a,b){let x=0;while(b){if(b&1)x^=a;a<<=1;if(a&64)a^=67;b>>=1;}return x;}
let powers=[1];for(let i=1;i<=63;i++)powers.push(fmul(powers[i-1],2));
assert(powers[63]===1&&new Set(powers.slice(0,63)).size===63);
const E=new Set([0,...powers.slice(0,63).filter((_,i)=>i%9===0)]);
assert(E.size===8&&[...E].every(x=>[...E].every(y=>E.has(x^y)&&E.has(fmul(x,y)))));
const F=new Set([0,1,powers[21],powers[42]]);
assert([...F].every(x=>[...F].every(y=>F.has(x^y)&&F.has(fmul(x,y)))));
const C=new Set([...E].filter(Boolean).flatMap(u=>[...F].filter(Boolean).map(v=>fmul(u,v))));
assert(C.size===21);
assert(new Set([0,1,2].flatMap(k=>[...C].map(x=>fmul(x,powers[k])))).size===63);
assert(64-new Set([...E,...F]).size===54);
const diagrams=new Set();
for(const z of spreads)for(const L of z)if(L.split(",").map(Number).some(x=>pairs.every(e=>(x>>e[0]&1)===(x>>e[1]&1))))diagrams.add(L);
assert(diagrams.size===13);
console.log("field controls: 3 Fano packets, 54 exact-degree-six points, 13 common-F2 carrier triples across marks");
