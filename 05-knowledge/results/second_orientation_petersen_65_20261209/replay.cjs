'use strict';
const R=n=>Array.from({length:n},(_,i)=>i), m=(a,n)=>(a%n+n)%n;
const eq=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify([a,b]));};
const pow=(x,e,n)=>{let y=1n;for(;e;e>>=1n,x=x*x%n)if(e&1n)y=y*x%n;return y;};
const gcd=(a,b)=>b?gcd(b,a%b):a;
const lcm=(a,b)=>a/gcd(a,b)*b;
const fibF=x=>{const t=BigInt(x)+1n;return Number((t+sqrt(5n*t*t))/2n-1n);};
function sqrt(x){if(x<2n)return x;let r=1n<<BigInt(Math.ceil(x.toString(2).length/2));for(;;){const t=(r+x/r)/2n;if(t>=r)return r;r=t;}}
const n=65, i=8, eta=Number(pow(3n,6n,65n));eq(eta,14);eq(m(eta*i,n),47);
eq(R(n).filter(t=>t*t%n===64),[8,18,47,57]);
const mul=(a,b,c,d)=>[a*c-b*d,a*d+b*c];
eq(mul(1,-2,-3,2),[1,8]);eq(mul(1,2,-3,2),[-7,-4]);
const cut=[641n,6700417n], N=cut[0]*cut[1], I=65536n;
const E=pow(3n,lcm(cut[0]-1n,cut[1]-1n)/2n,N);
eq(String(E),"2928082230");eq(cut.map(p=>String(E%p)),["640","1"]);
eq(String(E*I%N),"4248129914");
for(const j of [5,6,7,8]){
 const p=[641n,274177n,59649589127497217n,1238926361552897n][j-5], F=(1n<<BigInt(2**j))+1n,q=F/p;
 eq(String(p*q),String(F));
 const u=pow(3n,lcm(p-1n,q-1n)/2n,F);
 eq(String(u*u%F),"1");eq(u!==1n&&u!==F-1n,true);
}
let seen=new Set(),last;
for(let x=0;x<=5783;x++){let y=fibF(x), k=(x%65)*65+y%65;if(!seen.has(k)){seen.add(k);last=[x,x%65,y%65,y];}if(x===5782)eq(seen.size,4224);}
eq(last,[5783,63,62,9357]);eq(seen.size,4225);eq(fibF(65),105);
let x=0,y=1,period=0;do{[x,y]=[y,(x+y)%65];period++;}while(x!==0||y!==1);eq(period,140);
let g=R(10).map(()=>new Set());const edge=(a,b)=>{g[a].add(b);g[b].add(a);};
const pin=(j,s)=>4+2*j+s;
for(let j=0;j<3;j++){edge(0,1+j);edge(1+j,pin(j,0));edge(1+j,pin(j,1));}
for(let j=0;j<3;j++)for(let k=j+1;k<3;k++)for(let s=0;s<2;s++)edge(pin(j,s),pin(k,s^1));
for(const a of R(10)){eq(g[a].size,3);for(const b of R(a))eq([...g[a]].filter(x=>g[b].has(x)).length,g[a].has(b)?0:1);}
const stars=[];
for(let h=0;h<1024;h++){let S=R(10).filter(i=>h>>i&1);if(S.length>=4&&S.every(a=>S.every(b=>!g[a].has(b))))stars.push(S);}
eq(stars.length,5);eq(stars.map(A=>A.length),[4,4,4,4,4]);
const mark=k=>k===0?0:k<=3?[0,1,3,2][k]:pin([0,2,1][Math.floor((k-4)/2)],1-((k-4)%2));
eq(stars.filter(S=>JSON.stringify(S)===JSON.stringify(S.map(mark).sort((x,y)=>x-y))).length,1);
const graphLabels=[];
for(let s=12;s<12+65;s++)if((s*s-1)%65===63)graphLabels.push(s);
eq(graphLabels,[18,47,57,73]);
console.log('Verified 65 and F5–F8 contrast, Petersen duality, square roots, and the complete reversible 65 register.');

const rho=R(65).map(t=>R(65).filter(s=>s*s%65===t).length);
const phi=d=>R(d).filter(s=>gcd(BigInt(s),BigInt(d))===1n).length;
const ds=[1,5,13,65];eq(ds.map(d=>phi(65/d)),[48,12,4,1]);
for(const a of R(65))for(const b of R(65)){
 const gram=R(65).reduce((s,t)=>s+rho[(a+t)%65]*rho[(b+t)%65],0);
 eq(gram,ds.filter(d=>(a-b)%d===0).reduce((s,d)=>s+d*phi(65/d),0));
}
console.log('Exact 65 square-sum Gram kernel and all four divisor multiplicities verified.');
