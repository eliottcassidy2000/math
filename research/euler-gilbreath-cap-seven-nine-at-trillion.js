#!/usr/bin/env node
"use strict";
// Euler: exact cap-seven, lane-zero scan to 10^12.
// Adapted from Shannon's cap-six replay (087df022d5c6a67d379e9527f73b91d9a0b009e0).
// Length is the number of transitions, not the number of third-row entries.
// A strong base-2 witness only rejects; any survivor is checked by trial division.
const W0=1155, D=(a,b,c)=>Math.abs(Math.abs(a-b)-Math.abs(b-c));
const U=x=>[3,5,7,11].every(p=>x%p!==0);
function graph(H,R){
 let G=new Map;
 for(let u=0;u<W0;u++)if(U(u))
 for(let a=1;a<=H;a++)for(let b=1;b<=H;b++)for(let c=1;c<=H;c++){
  if(!U(u-c)||!U(u-c-b)||!U(u-c-b-a)||D(a,b,c)%3!==R)continue;
  let L=[];
  for(let d=1;d<=H;d++)if(U(u+d)&&D(b,c,d)%3===R&&D(b,c,d)!==D(a,b,c))
   L.push(1000*((u+d)%W0)+100*b+10*c+d);
  G.set(1000*u+100*a+10*b+c,L);
 }
 return G;
}
function maxwalk(G){
 let memo=new Map,active=new Set;
 function h(x){if(memo.has(x))return memo.get(x);
  if(active.has(x))throw Error('cycle');active.add(x);
  let m=0;for(let y of G.get(x))m=Math.max(m,1+h(y));
  active.delete(x);memo.set(x,m);return m;
 }
 let m=-1;for(let x of G.keys())m=Math.max(m,h(x));return m;
}
function catalog(H,R,L){
 let G=graph(H,R),out=new Map;
 function rec(v,w,k,s){
  if(!k){if(!out.has(w))out.set(w,new Set);out.get(w).add(s);return;}
  for(let u of G.get(v))rec(u,w+(u%10),k-1,s);
 }
 for(let v of G.keys()){
  let w=String(v%1000),s=(Math.floor(v/1000)-[...w].reduce((z,c)=>z+ +c,0)+W0)%W0;
  rec(v,w,L,s);
 }
 return out;
}
const expected=[[-1,-1,-1],[0,-1,-1],[0,0,0],[0,0,0],[8,0,0],[10,2,0],[14,7,0],[27,7,6],[28,9,6]];
for(let H=1;H<=9;H++)for(let R=0;R<3;R++)
 if(maxwalk(graph(H,R))!==expected[H-1][R])throw Error('wheel');
const flag=new Uint8Array(1000002),ps=[];
for(let p=2;p<flag.length;p++)if(!flag[p]){ps.push(p);for(let j=p*p;j<flag.length;j+=p)flag[j]=1;}
function least(n){for(let p of ps){if(p*p>n)return 0;if(n%p===0)return p;}throw Error('bound');}
function scan(w,phase,X){
 let o=[0];for(let g of w)o.push(o.at(-1)+2*+g);
 let os=new Set(o),A=[...phase].map(s=>{let a=2*s%1155;return a%2?a:a+1155;});
 let W=2310;
 for(let p of [13,17,19,23,29]){
  let B=[];for(let a of A)for(let j=0;j<p;j++){let b=a+j*W;if(o.every(x=>(b+x)%p))B.push(b);}
  A=B;W*=p;
 }
 const block=ps.filter(p=>p>=31&&p<2000).sort((p,q)=>new Set(o.map(x=>x%q)).size/q-new Set(o.map(x=>x%p)).size/p);
 const tab=block.map(p=>{let a=new Uint8Array(p);for(let x of o)a[(p-x%p)%p]=1;return a;});
 let tested=0,live=0,allPrime=[],adj=[],maxReject=0,small=[];
 function mr(n){const N=BigInt(n);let d=N-1n,s=0;while((d&1n)===0n){d>>=1n;s++;}let b=2n,t=1n;for(;d;d>>=1n,b=b*b%N)if(d&1n)t=t*b%N;if(t===1n||t===N-1n)return true;for(let j=1;j<s;j++){t=t*t%N;if(t===N-1n)return true;}return false;}
 function inspect(n,recordSmall=false){
  if(!recordSmall && !o.every(x=>mr(n+x)))return;
  for(let x of o){let d=least(n+x);if(d){if(!recordSmall)maxReject=Math.max(maxReject,d);return;}}
  let missing=[];for(let x=2;x<o.at(-1);x+=2)if(!os.has(x)&&!least(n+x))missing.push(x);
  if(recordSmall){small.push([n,missing]);return;}
  allPrime.push([n,missing]);if(!missing.length)adj.push(n);
 }
 const B=block.slice(0,24).map((p,i)=>{
 const rows=[];for(let r=0;r<p;r++){const row=new Uint32Array(5);for(let j=0;j<160;j++)if(!tab[i][(r+j*(W%p))%p])row[j>>5]|=1<<(j%32);rows.push(row);}return rows;});
 for(let a of A){
 const lo=a<=2000?1:0, hi=Math.floor((X-a)/W);if(hi>159)throw Error("band");tested+=Math.max(0,hi-lo+1);
 let z0=-1,z1=-1,z2=-1,z3=-1,z4=-1, stopped=false;
 for(let i=0;i<B.length;i++){const r=B[i][a%block[i]];z0&=r[0];z1&=r[1];z2&=r[2];z3&=r[3];z4&=r[4];if(!(z0|z1|z2|z3|z4)){stopped=true;break;}}
 if(stopped)continue;
 for(let j=0;j<5;j++){let bits=[z0,z1,z2,z3,z4][j];while(bits){const x=bits&-bits,k=(j<<5)+31-Math.clz32(x);bits^=x;if(k<lo||k>hi)continue;const n=a+W*k;let ok=true;for(let i=B.length;i<block.length;i++)if(tab[i][n%block[i]]){ok=false;break;}if(ok){live++;inspect(n);}}}
 }
 for(let n=3;n<=2000;n+=2)inspect(n,true);
 return {w,classes:A.length,tested,live,allPrime,adj,maxReject,small};
}


const answer=[9,10].map(L=>Array.from(catalog(7,0,L),([w,p])=>{
 const {classes,tested,live,allPrime,adj,small}=scan(w,p,1e12);
 return {w,classes,tested,live,allPrime,adj,small};
}));
const expectedCensus=[
 [
  {
   "w": "376515451545",
   "classes": 94248,
   "tested": 14567631,
   "live": 397,
   "allPrime": [],
   "adj": [],
   "small": []
  },
  {
   "w": "376515451567",
   "classes": 576000,
   "tested": 89030459,
   "live": 2415,
   "allPrime": [],
   "adj": [],
   "small": []
  },
  {
   "w": "765154515451",
   "classes": 48960,
   "tested": 7567585,
   "live": 208,
   "allPrime": [],
   "adj": [],
   "small": []
  },
  {
   "w": "765154515673",
   "classes": 576000,
   "tested": 89030574,
   "live": 2437,
   "allPrime": [
    [
     851851414823,
     [
      8,
      24,
      84
     ]
    ],
    [
     591027781433,
     []
    ]
   ],
   "adj": [
    591027781433
   ],
   "small": []
  },
  {
   "w": "651545154515",
   "classes": 71400,
   "tested": 11036072,
   "live": 327,
   "allPrime": [],
   "adj": [],
   "small": []
  },
  {
   "w": "515451545156",
   "classes": 71400,
   "tested": 11036064,
   "live": 323,
   "allPrime": [],
   "adj": [],
   "small": []
  },
  {
   "w": "154515451567",
   "classes": 48960,
   "tested": 7567617,
   "live": 221,
   "allPrime": [],
   "adj": [],
   "small": []
  },
  {
   "w": "545154515673",
   "classes": 94248,
   "tested": 14567607,
   "live": 394,
   "allPrime": [],
   "adj": [],
   "small": []
  },
  {
   "w": "724272427242",
   "classes": 186624,
   "tested": 28845894,
   "live": 774,
   "allPrime": [],
   "adj": [],
   "small": []
  },
  {
   "w": "724272427246",
   "classes": 171072,
   "tested": 26442039,
   "live": 686,
   "allPrime": [],
   "adj": [],
   "small": [
    [
     53,
     [
      6,
      8,
      20,
      36,
      50,
      54,
      84,
      96
     ]
    ]
   ]
  },
  {
   "w": "242724272427",
   "classes": 186624,
   "tested": 28845880,
   "live": 776,
   "allPrime": [],
   "adj": [],
   "small": []
  },
  {
   "w": "642724272427",
   "classes": 171072,
   "tested": 26442041,
   "live": 667,
   "allPrime": [],
   "adj": [],
   "small": []
  }
 ],
 [
  {
   "w": "3765154515451",
   "classes": 40320,
   "tested": 6232129,
   "live": 72,
   "allPrime": [],
   "adj": [],
   "small": []
  },
  {
   "w": "3765154515673",
   "classes": 322560,
   "tested": 49857089,
   "live": 612,
   "allPrime": [],
   "adj": [],
   "small": []
  },
  {
   "w": "7651545154515",
   "classes": 30240,
   "tested": 4674096,
   "live": 64,
   "allPrime": [],
   "adj": [],
   "small": []
  },
  {
   "w": "6515451545156",
   "classes": 25920,
   "tested": 4006381,
   "live": 56,
   "allPrime": [],
   "adj": [],
   "small": []
  },
  {
   "w": "5154515451567",
   "classes": 30240,
   "tested": 4674104,
   "live": 65,
   "allPrime": [],
   "adj": [],
   "small": []
  },
  {
   "w": "1545154515673",
   "classes": 40320,
   "tested": 6232139,
   "live": 82,
   "allPrime": [],
   "adj": [],
   "small": []
  },
  {
   "w": "7242724272427",
   "classes": 126720,
   "tested": 19586705,
   "live": 222,
   "allPrime": [],
   "adj": [],
   "small": []
  }
 ]
];
if(JSON.stringify(answer)!==JSON.stringify(expectedCensus))throw Error("certificate mismatch");
// The base wheel can miss runs starting at small primes: check actual adjacency directly.
for(let i=1;ps[i]<=2000;i++){
 const g=ps.slice(i+1,i+13).map((p,j)=>(p-ps[i+j])/2);
 if(g.some(x=>x>7))continue;
 const d=g.slice(2).map((x,j)=>D(g[j],g[j+1],x));
 if(d.every((x,j)=>x%3===0&&(j===0||x!==d[j-1])))throw Error("early nine-run");
}
console.log(JSON.stringify(answer,null,2));
