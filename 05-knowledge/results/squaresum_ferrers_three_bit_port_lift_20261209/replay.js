
// node replay.js
const require=(q,m)=>{if(!q)throw Error(m)};
const mod=(n,m)=>(n%m+m)%m;
const gcd=(a,b)=>b?gcd(b,a%b):a;
const names=["010","000","001","100","101"];
const fib=[0n,1n]; while(fib.at(-1)<10n**30n)fib.push(fib.at(-1)+fib.at(-2));
function read(n){let B=0n,w=[0,0,0];for(let j=fib.length-1;j>=2;j--)if(fib[j]<=n){n-=fib[j];B+=fib[j-1];if(j<=4)w[j-2]=1;} require(n===0n,"digit greedy");return [w.join(""),B];}
function cls(o,e){let a=o*o-e*e,b=2*o*e,c=o*o+e*e;return [a*a,b*b/2,c*c,b*b];}
for(let l=4;l<=9;l++){
 let m=2**l,F=new Set(),G=new Set();
 for(let c=0;c<m;c+=2)for(let o=1;o<m;o+=2){
  let [A,B]=cls(o,c);F.add((A%m)*m+(B%m));
 }
 for(let k=0;k<m;k++)for(let A=1+8*(k%2);A<m;A+=16)G.add(A*m+8*k*k%m);
 require(F.size===G.size&&[...F].every(x=>G.has(x)),"dyadic endpoint classification "+l);
}
function chain(A,M) {
 const p=Array.from({length:M},(_,i)=>i%2?mod((i+1)/2*A-M/2,M):mod(M/2-i/2*A,M));
 require(new Set(p).size===M&&p.at(-1)===0&&p.at(-2)===A,"Hamilton path endpoints");
 require(p.slice(1).every((x,i)=>[A,M,A+M].includes(x+p[i])),"literal edges");
 return p;
}
const p0=chain(9,16);
for(const [o,e] of [[3,2],[11,6],[17,10]]){
 const [A,B,C,M]=cls(o,e), p=chain(A,M);
 for(let i=0;i<M;i++)require(p[i]%16===p0[(i%32<16?i%16:15-i%16)],"alternating quotient");
}
const add=([x,y],[u,v])=>[x+u,y+v], neg=([x,y])=>[-x,-y];
function sign([x,y]){
 const a=2*x-y,b=y;
 if(!a)return Math.sign(b);if(!b||Math.sign(a)===Math.sign(b))return Math.sign(a);
 return Math.sign(a)*Math.sign(a*a-5*b*b);
}
const less=(a,b)=>sign(add(a,neg(b)))<0, int=n=>[n,0], alpha=[0,1];
const max=(...xs)=>xs.reduce((a,b)=>less(a,b)?b:a);
const min=(...xs)=>xs.reduce((a,b)=>less(a,b)?a:b);
const cuts=[[-1,1],[-2,3],[-3,5],[-1,2],[-2,4],[0,1]];
const triangular=[], masks=new Map(), triples=new Set();
for(let i=0;i<5;i++) {
 let row=[];
 for(let j=0;j<5;j++) {
  const allowed=new Map(),lo=add(cuts[i],cuts[j]),hi=add(cuts[i+1],cuts[j+1]);
  for(let c=-1;c<=1;c++)for(let k=0;k<5;k++)
   if(less(max(lo,add(alpha,int(-c-1)),add(cuts[k],int(-c))),min(hi,add(alpha,int(-c)),add(cuts[k+1],int(-c))))){
    (allowed.get(c)??(allowed.set(c,[]),allowed.get(c))).push(names[k]);
    triples.add([names[i],names[j],names[k]].join("/"));
   }
  if(allowed.size>1){
   const flip=[...allowed].map(([c,W])=>[c,new Set(W.map(w=>w[0]))]);
   require(flip.length===2&&flip.every(x=>x[1].size===1)&&[...flip[0][1]][0]!==[...flip[1][1]][0],"unit probe");
  }
  masks.set([names[i],names[j]].join("/"),allowed);row.push([...allowed.keys()].join("/"));
 }
 triangular.push(row);
}
require(triples.size===65&&[...masks.values()].filter(q=>q.size===2).length===10,"carry counts");
const seen=new Set();
for(let t=0n;t<15000n;t++){
 const e=2n+4n*t,o=3n+8n*t;
 require(gcd(e,o)===1n,"primitive family");
 const A=(o*o-e*e)**2n,B=2n*o*o*e*e;
 require(A%16n===9n&&B%16n===8n,"port residues");
 const [wa,xa]=read(A),[wb,xb]=read(B),[wc,xc]=read(A+B);
 const c=Number(xc-xa-xb);
 require(masks.get([wa,wb].join("/")).get(c)?.includes(wc),"exact digit/carry replay");
 seen.add([wa,wb,wc].join("/"));
}
require(seen.size===65,"witness all allowed triples");
console.log({orderedPairs:masks.size,threeMarkTriples:seen.size,carryTable:triangular});
