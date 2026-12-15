// Standalone Node.js replay. No dependencies.
const mod=(a,m)=>(a%m+m)%m;
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function trip(a,b,c){const u=b-a,v=c-b,G=gcd(u,v);return G?[G,Math.max(Math.abs(u),Math.abs(v),Math.abs(u+v)),mod((u+v)/G,2)]:[0,0,0];}
function edges([G,R,e]){
 if(!G)return [[0,0]];
 const H=R/G,out=new Map();
 function keep(a,b){if(Math.max(Math.abs(a),Math.abs(b),Math.abs(a+b))!==H||gcd(a,b)!==1||mod(a+b,2)!==e)return;out.set(a+","+b,[G*a,G*b]);}
 for(let k=-H;k<=H;k++)for(let s of [-H,H]){keep(s,k);keep(k,s);keep(k,s-k);}
 return [...out.values()];
}
function lift(S,W,wants=null){
 const Es=S.map(s=>edges(s));if(wants)for(let i=0;i<Es.length;i++)Es[i]=Es[i].filter(([a,b])=>wants[i].includes(Math.abs(Math.abs(a)-Math.abs(b))));
 const buckets=Es.map(E=>{const m=new Map();for(const [a,b] of E){if(!m.has(a))m.set(a,[]);m.get(a).push(b);}return m;});
 const U=Array.from({length:W},(_,i)=>i).filter(i=>gcd(i,W)===1);
 const make=(d,p,q)=>d+","+p+","+q;
 let K=new Map();
 for(const d of buckets[0].keys())for(const p of U)for(const q of U)K.set(make(d,p,q),[d,p,q]);
 let counts=[K.size];
 for(const B of buckets){
  const J=new Map();
  for(const [d,p,q] of K.values()){
   const r=mod(2*q-p+2*d,W);if(gcd(r,W)!==1)continue;
   for(const b of B.get(d)??[])J.set(make(b,q,r),[b,q,r]);
  }
  counts.push(J.size);K=J;
 }
 let accepting=0;
 for(const [d,p,q] of K.values())if(gcd(mod(2*q-p+2*d,W),W)===1)accepting++;
 return {accepting,counts};
}
function primeS(primes){const z=primes.slice(1).map((x,i)=>(x-primes[i])/2);return z.slice(2).map((x,i)=>trip(z[i],z[i+1],x));}
function options(S,W){
 const masks=S.map(s=>[...new Set(edges(s).map(([a,b])=>Math.abs(Math.abs(a)-Math.abs(b))))]);
 let ans=[];
 function walk(A){if(A.length===masks.length){if(lift(S,W,A.map(x=>[x])).accepting)ans.push(A);return;}for(const x of masks[A.length])walk([...A,x]);}
 walk([]);return ans;
}
function shellAndPinnedChecks(){
let count=0;
for(let h=1;h<=120;h++){
 const phi=Array.from({length:h},(_,i)=>i+1).filter(x=>gcd(x,h)===1).length;
 for (const e of [0,1]){
 const E=edges([1,h,e]);
 if(E.length!==(e?4:2)*phi)throw Error([h,e,E.length,phi]);
 const slow=[];for(let a=-h;a<=h;a++)for(let b=-h;b<=h;b++){
  if(Math.max(Math.abs(a),Math.abs(b),Math.abs(a+b))===h&&gcd(a,b)===1&&mod(a+b,2)===e)slow.push([a,b]);
 }
 if(JSON.stringify(E.map(String).sort())!==JSON.stringify(slow.map(String).sort()))throw Error([h,e]);
 count++;
 }
}
function sieve(N){const m=new Uint8Array(N),p=[];for(let j=2;j<N;j++)if(!m[j]){p.push(j);for(let k=j*j;k<N;k+=j)m[k]=1;}return p;}
const p=sieve(9000);
const reports=[];
for(const n of [389,977,6977]){
 const i=p.indexOf(n);if(i<0)continue;let P=p.slice(i,i+7),S=primeS(P);
 reports.push({P,S,seedOnly:options(S,1),wheel3:options(S,3),wheel105:options(S,105)});
}
return {count,reports};
}
function scan(width){

function sieve(N){const m=new Uint8Array(N),p=[];for(let j=2;j<N;j++)if(!m[j]){if(j>5)p.push(j);for(let k=j*j;k<N;k+=j)m[k]=1;}return p;}
function spectra(S){
 const B=S.map(s=>{const m=new Map();for(const [a,b] of edges(s)){if(!m.has(a))m.set(a,[]);m.get(a).push(b);}return m;});
 const A=new Array(S.length+1);
 const u=new Set(),v=new Set(),w=new Set();
 function check(W){for(let p=0;p<W;p++)if(gcd(p,W)===1)for(let q=0;q<W;q++)if(gcd(q,W)===1){
  let P=p,Q=q,ok=true;for(const d of A){const R=mod(2*Q-P+2*d,W);if(gcd(R,W)!==1){ok=false;break;}P=Q;Q=R;}if(ok)return true;
 }return false;}
 let paths=0;
 function go(i,a){A[i]=a;if(i<B.length){for(const b of B[i].get(a)??[])go(i+1,b);return;}
  paths++;
  let x=A.map(Math.abs);while(x.length>1)x=x.slice(1).map((z,k)=>Math.abs(z-x[k]));
  u.add(x[0]);
  if(v.has(x[0])&&w.has(x[0]))return;
  if(!check(3))return;
  v.add(x[0]);if(!w.has(x[0])&&check(15))w.add(x[0]);
 }
 for(const x of B[0].keys())go(0,x);
 return {u:[...u].sort((a,b)=>a-b),v:[...v].sort((a,b)=>a-b),w:[...w].sort((a,b)=>a-b),paths};
}
const p=sieve(100000),records=[],seen=new Map();
const count={checked:0,strict3:0,strict5:0,capOne3:0,capOne5:0,empty:0};
for(let i=0;i+width-1<p.length;i++){
 const P=p.slice(i,i+width),S=primeS(P),key=String(S);
 let r=seen.get(key);if(!r){r=spectra(S);seen.set(key,r);}
 let x=P.slice(1).map((v,j)=>(v-P[j])/2);while(x.length>1)x=x.slice(1).map((z,k)=>Math.abs(z-x[k]));
 if(!r.w.includes(x[0]))throw Error(JSON.stringify({P,S,r,x}));
 count.checked++;
 if(r.v.length<r.u.length)count.strict3++;
 if(r.w.length<r.v.length){count.strict5++;if(count.strict5<5)records.push({P,S,r,strict5:true});}
 if(r.v.at(-1)<=1&&r.u.at(-1)>1){count.capOne3++;if(count.capOne3<=4)records.push({P,S,r,which:3});}
 if(r.w.at(-1)<=1&&r.v.at(-1)>1){count.capOne5++;if(count.capOne5<=4)records.push({P,S,r,which:5});}
}
return {count,records,signatures:seen.size};
}
console.log(JSON.stringify({shellAndPinnedChecks:shellAndPinnedChecks(),seven:scan(7),nine:scan(9)},null,2));
