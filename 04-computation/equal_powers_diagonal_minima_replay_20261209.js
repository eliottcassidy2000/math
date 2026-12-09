'use strict';

function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function combos(powers,k,{distinct=false,cap=Infinity}={},f) {
 const p=powers.length-1, v=[];
 function go(lo,r,s,used){
   if(!r) {f(v,s,used);return;}
   for(let x=lo;x<=p-(distinct?r-1:0);x++) {
     if(s+r*powers[x]>cap)break;
     v.push(x);go(x+Number(distinct),r-1,s+powers[x],used|(1n<<BigInt(x)));v.pop();
   }
 }go(1,k,0,0n);
}
function search(k,B,distinct,cap=Infinity){
 const p=Array.from({length:B+1},(_,i)=>i**k), tab=new Map();
 combos(p,k-1,{distinct,cap},(v,s,m)=>{
  if(!tab.has(s))tab.set(s,[]);
  tab.get(s).push([v.slice(),m]);
 });
 let bestMax=Infinity,bestSum=Infinity,maxHits=[],sumHits=[],total=0;
 combos(p,k,{distinct,cap},(v,s,m)=>{
  if(!tab.has(s))return;
  for(const [w,n] of tab.get(s)){
   if((m&n)!==0n)continue;
   if([...v,...w].reduce(gcd)!==1)continue;
   const M=Math.max(v.at(-1),w.at(-1));total++;
   if(M<bestMax){maxHits=[];bestMax=M;}
   if(s<bestSum){sumHits=[];bestSum=s;}
   if(M===bestMax)maxHits.push([v.slice(),w,s]);
   if(s===bestSum)sumHits.push([v.slice(),w,s]);
  }
 });
 return {k,B,distinct,bestMax,bestSum,maxHits,sumHits,total};
}
const test=[
 [
  2,
  false,
  [
   3,
   4
  ],
  [
   5
  ]
 ],
 [
  2,
  true,
  [
   3,
   4
  ],
  [
   5
  ]
 ],
 [
  3,
  false,
  [
   4,
   4,
   6
  ],
  [
   1,
   7
  ]
 ],
 [
  3,
  true,
  [
   1,
   5,
   9
  ],
  [
   7,
   8
  ]
 ],
 [
  4,
  false,
  [
   4,
   4,
   4,
   5
  ],
  [
   2,
   3,
   6
  ]
 ],
 [
  4,
  true,
  [
   2,
   3,
   5,
   12
  ],
  [
   4,
   9,
   11
  ]
 ],
 [
  5,
  false,
  [
   2,
   3,
   7,
   8,
   11
  ],
  [
   5,
   6,
   10,
   10
  ]
 ],
 [
  5,
  true,
  [
   1,
   6,
   7,
   11,
   15
  ],
  [
   5,
   8,
   13,
   14
  ]
 ],
 [
  6,
  false,
  [
   2,
   7,
   8,
   9,
   10,
   12
  ],
  [
   4,
   4,
   5,
   6,
   13
  ]
 ],
 [
  6,
  true,
  [
   2,
   6,
   7,
   9,
   16,
   17
  ],
  [
   1,
   10,
   11,
   13,
   18
  ]
 ],
 [
  7,
  false,
  [
   4,
   4,
   5,
   6,
   9,
   9,
   15
  ],
  [
   1,
   2,
   11,
   12,
   13,
   13
  ]
 ],
 [
  7,
  true,
  [
   6,
   10,
   12,
   15,
   17,
   18,
   20
  ],
  [
   2,
   5,
   7,
   9,
   11,
   22
  ]
 ]
];

function ok(x){if(!x)throw Error("certificate failed");}
function sum(v,k){return v.reduce((s,x)=>s+x**k,0);}
function nthFloorRoot(s,k){let r=0;while((r+1)**k<=s)r++;return r;}
const report=test.map(([k,d,x,y])=>{
 const s=sum(x,k);ok(s===sum(y,k));const b=nthFloorRoot(s,k);
 ok(Number.isSafeInteger(k*b**k));
 const z=search(k,b,d);
 ok(z.bestSum===s&&z.bestMax===Math.max(...x,...y)&&z.sumHits.length===1);
 ok(JSON.stringify(z.sumHits[0])===JSON.stringify([x,y,s]));
 return {k,distinct:d,cutoff:b,sum:s,max:z.bestMax,maxHits:z.maxHits};
});
const P=[2n,3n,5n,12n,4n,9n,11n],u=[-4n,2n,-10n,1n,-11n,-2n,2n],
 w0=[123n,-8n,0n,0n,12n,0n,0n], w1=[-8n,0n,0n,0n,-1n,0n,0n];
const sign=i=>i<4?1n:-1n;
const M=(v,k)=>v.reduce((s,x,i)=>s+sign(i)*P[i]**BigInt(4-k)*x**BigInt(k),0n);
const B=(v,w)=>v.reduce((s,x,i)=>s+sign(i)*P[i]**2n*x*w[i],0n);
function bgcd(x,y){x=x<0n?-x:x;y=y<0n?-y:y;while(y)[x,y]=[y,x%y];return x;}
function Q(v){
 ok(M(v,1)===0n&&M(v,2)===0n);
 const C=M(v,3),D=M(v,4),a=P.map((x,i)=>4n*C*v[i]-D*x);
 const g=a.reduce(bgcd);ok(g>0n);
 const b=a.map(x=>x/g);ok(b.reduce((s,x,i)=>s+sign(i)*x**4n,0n)===0n);
 return b;
}
ok(M(P,4)===0n&&M(u,3)===216n&&M(u,4)===-4400n);
ok(M(w0,1)===0n&&M(w1,1)===0n&&B(u,w0)===0n&&B(u,w1)===-48n);
const fam=[];for(const n of [0n,1n,-1n]){
 const w=w0.map((x,i)=>100n*x+n*w1[i]);
 const v=u.map((x,i)=>M(w,2)*x-2n*B(u,w)*w[i]);
 const a=Q(v);
 ok(a.every(x=>x>0n)&&new Set(a).size===7);fam.push(a.map(String));
}
ok(fam[0].join(',')==='334,933,835,3354,506,2367,3133'&&new Set(fam.map(v=>v.join(','))).size===3);
const answer={report,familyExamples:fam};
if(typeof console!=="undefined") console.log(JSON.stringify(answer,null,2));