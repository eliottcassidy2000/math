// Run with Node.js; no dependencies.
'use strict';
function determinant(A){
 let d=1n,sgn=1n,n=A.length;
 A=A.map(r=>r.map(BigInt));
 for(let k=0;k<n-1;k++){
   let i=k;while(i<n&&!A[i][k])i++;
   if(i===n)return 0n;
   if(i!==k){[A[i],A[k]]=[A[k],A[i]];sgn=-sgn;}
   const u=A[k][k];
   for(i=k+1;i<n;i++){
     for(let j=k+1;j<n;j++)A[i][j]=(u*A[i][j]-A[i][k]*A[k][j])/d;
     A[i][k]=0n;
   }
   d=u;
 }
 const x=sgn*A[n-1][n-1];return x<0n?-x:x;
}
const phi=(p,n)=>n>0?(p-1)*p**(n-1):0;
let seed=620361593;
const rand=n=>(seed=(Math.imul(seed,1664525)+1013904223)>>>0)%n;
const val=(x,p)=>{let i=0;while(x%p===0){x/=p;i++;}return i;};
let tests=0, gapped=0, weighted=0, primesElsewhere=0;
for(const [p,e,S] of [[2,3,16],[2,4,30],[2,5,42],[2,6,25],[3,3,32],[3,4,22],[5,2,18]])for(let trial=0;trial<S;trial++){
 const n=p**e,T=[],W=new Map(),w=[];
 const sel=trial===0?((1<<e)-1):1+rand((1<<e)-1);
 for(let t=0;t<e;t++)if(sel>>t&1){
   const pt=p**t, pe=n/pt;
   let a;do{a=1+(rand(4093)% (pe-1));}while(a%p===0);
   const c=trial%2===0?1:(2+(rand(57)%9))*(trial%4===1?-1:1);
   T.push(t);w.push(Math.abs(c));W.set(pt*a,c);
 }
 if(T.some((t,i)=>i&&t>T[i-1]+1))gapped++;
 if(trial%2)weighted++;
 const keys=new Map();
 for(let x=1;x<n;x++){
    const i=val(x,p),t=T.find(t=>t>=i);if(t===undefined)continue;
    const key=[i,(x/p**i)%p**(e-t)].join(':');
    if(!keys.has(key))keys.set(key,[]);
    keys.get(key).push(x);
 }
 const rows=[...keys.values()].map(a=>a[0]);
 let expectedP=0,expectedRank=0,expected=1n;
 for(let k=0;k<T.length;k++){
   const t=T[k],prev=k?T[k-1]:-1,next=T[k+1]??e;
   const f=phi(p,e-t),fn=phi(p,e-next);
   expectedRank+=(t-prev)*f;
   expectedP+=(t-prev)*(prev+1)*f;
   expected*=BigInt(w[k])**BigInt((t+1)*(f-fn));
 }
 expected*=BigInt(p)**BigInt(expectedP);
 if(rows.length!==expectedRank)throw Error('rank');
 if(determinant(rows.map(x=>rows.map(y=>W.get(x*y%n)??0)))!==expected)
   throw Error([p,e,T,w,'det']);
 for(const xs of keys.values())for(const x of xs)
   for(let y=0;y<n;y++)if((W.get(x*y%n)??0)!==(W.get(xs[0]*y%n)??0))throw Error('duplicate');
 // Choosing a complete set of different lifts independently does not change the minor.
 const ys=[...keys.values()].map(xs=>xs.at(-1));
 if(determinant(ys.map(x=>rows.map(y=>W.get(x*y%n)??0)))!==expected)throw Error('lift');
 tests++;
 for(let c of w){while(c%p===0)c/=p;if(c>1){primesElsewhere++;break;}}
}
const A=Array.from({length:4},(_,j)=>Array.from({length:4},(_,k)=>+[1,2,4].includes((j+1)*(k+1)%5)));
if(determinant(A)!==3n)throw Error('higher multiplicity foreign torsion');
console.log({tests,gapped,weighted,primesElsewhere,unitTripleMod5:3});
