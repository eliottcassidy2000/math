'use strict';
function ok(x){if(!x)throw Error("certificate failed");}
function prime(n){if(n<2)return false;for(let p=2;p*p<=n;p++)if(n%p===0)return false;return true;}
function sqfree(n){for(let p=2;p*p<=n;p++)if(n%(p*p)===0)return false;return true;}
function odd(n){while(n%2===0)n/=2;return n;}
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function residue(x,m){return (x%m+m)%m;}
function add(A,k,d,a){const z=k%2;A[z][0]+=BigInt(d);if(odd(a)%4===3)A[z][1]+=BigInt(d);}
for(const X of [5,20,70,150]){
 const direct=[[0n,0n],[0n,0n]], slots=[[0n,0n],[0n,0n]];
 for(let k=1;k<=X;k++)for(let d=1;d<k*k;d++)if((k*k)%d===0)add(direct,k,d,d);
 for(let a=1;a<=X;a++)if(sqfree(a))for(let b=1;a*b<=X;b++)if(a*b!==1)
  for(let c=1;a*b*c<=X;c++)add(slots,a*b*c,a*c*c,a);
 ok(direct.flat().every((v,j)=>v===slots.flat()[j]));
}
let Z=0,B=0;
for(let n=1;n<=200000;n++){Z+=1/n**3;if(n%2)B+=(n%4===1?1:-1)/n**2;}
const Q2=Math.PI**2/8, Q4=Math.PI**4/96;
const AS=Q2/Q4, LS=B/Q4, W=Z*7/8;
const K=AS*W, N=(AS-LS)*W/2;
const percentages={odd:N/(K-1),even:13/7*N/(13/7*K-1),all:10/7*N/(10/7*K-1),
fixed:[0,1,2,3,4].map(r=>N/(K-1/(2-4**(-r))))};
function wheel(P){
 let A=AS,L=LS,w=W;
 for(const p of P){A/=1+1/p**2;L/=1+(p%4===1?1:-1)/p**2;w*=1-1/p**3;}
 return w*(A-L)/2/(w*A-1);
}
percentages.cleanDecades=wheel([5]);percentages.wheel210=wheel([3,5,7]);
ok(percentages.all.toFixed(6)==='0.284502'&&percentages.odd.toFixed(6)==='0.590598'&&percentages.even.toFixed(6)==='0.222428');
let q=3n;const Q=(i)=>i===0n?1n:i===1n?q:q**i-q**(i-1n);
function field(r){
 let D=0n,N=0n;
 for(let a=0n;a<=r;a++)for(let b=0n;a+b<=r;b++)if(a+b>0n){const c=r-a-b;
   const w=Q(a)*q**(a+b+3n*c);D+=w;if(a%2n)N+=w;
 }
 return [D,N];
}
const [D,F]=field(22n);ok(Math.abs(Number(F)/Number(D)-13/20)<1e-9);
const digits=[1,3,7,9], offs=[0,2,6,8];
const wheelCounts=digits.map(d=>Array.from({length:210},(_,i)=>i).filter(i=>gcd(i,210)===1&&i%10===d).length);
ok(wheelCounts.every(x=>x===12));
const classes=Array.from({length:210},(_,i)=>i).filter(j=>offs.every(d=>gcd(j+d,210)===1));
ok(classes.join(',')==='11,101,191');
ok(classes.map(x=>residue(-x-8,210)).join(',')==='191,101,11');
ok(classes.map(x=>residue(-x-8,420)).join(',')==='401,311,221');
for(let k=0;k<50;k++)for(const d of digits){
 const chi4=(10*k+d)%4===1?1:-1,chi5=d===1||d===9?1:-1;
 ok(chi4===(k%2?-1:1)*chi5);
}

function jac(a,p){let x=a%p,y=1,n=(p-1)/2;while(n){if(n&1)y=y*x%p;x=x*x%p;n>>=1;}return y===1?1:-1;}
function perms(V){return V.length?V.flatMap((x,i)=>perms(V.filter((_,j)=>j!==i)).map(t=>[x,...t])):[[]];}
const I=[0,1,2,3],P=perms(I), pairs=I.flatMap(i=>I.slice(i+1).map(j=>[i,j]));
function one(p){
 const E=p.map((x,i)=>p.map((y,j)=>i<j?jac(x,y)===1:i>j?jac(y,x)!==1:false));
 const E1=p.map((x,i)=>p.map((y,j)=>i<j?jac(y,x)===1:i>j?jac(x,y)!==1:false));
 const h=A=>P.filter(v=>v.every((x,k)=>!k||A[v[k-1]][x])).length;
 return {p,first:h(E),second:h(E1),e:E.map(row=>row.reduce((s,v,i)=>s+(v?1<<i:0),0)),f:E1.map(row=>row.reduce((s,v,i)=>s+(v?1<<i:0),0)),flips:pairs.filter(([i,j])=>E[i][j]!==E1[i][j])};
}

const games=[[11,13,17,19],[101,103,107,109],[191,193,197,199]].map(p=>{ok(p.every(prime));return one(p);});
ok(games.map(a=>[a.first,a.second].join(':')).join(',')==='5:3,3:1,3:1');
const result={percentages,finiteField:Number(F)/Number(D),wheelCounts,classes,games};
if(typeof console!=="undefined")console.log(JSON.stringify(result,null,2));
