function hp(a){
 const n=a.length,N=1<<n,z=N-1;const f=new Uint32Array(N*n);
 for(let m=1;m<N;m++)for(let t=m;t;t&=t-1){
 const x=t&-t,j=31-Math.clz32(x),r=m^x;
 let y=0;if(!r)y=1;else for(let p=r&~a[j];p;p&=p-1)y+=f[r*n+31-Math.clz32(p&-p)];
 f[m*n+j]=y;
 }
 let h=0;for(let j=0;j<n;j++)h+=f[z*n+j];return h;
}

function targets(){
 const wanted=new Set([11,15,17,19,27,37,43,67,163]),bank={};
 for(let n=4;n<=7&&wanted.size;n++){
  const E=[];for(let u=0;u<n;u++)for(let v=u+2;v<n;v++)E.push([u,v]);
  for(let m=0;m<1<<E.length&&wanted.size;m++){
   const a=Array.from({length:n},(_,i)=>i+1<n?1<<(i+1):0);
   E.forEach(([u,v],k)=>{if(m>>k&1)a[u]|=1<<v;else a[v]|=1<<u;});
   const h=hp(a);if(wanted.delete(h))bank[h]=a;
  }
 }
 return bank;
}
const ok=x=>{if(!x)throw Error("check failed");};
const levels=[11,15,17,19,21,27,37,43,67,163], cm=[11,19,27,43,67,163];
const rational=[3,4,2,1,4,1,2,1,1,1];
const genus=[1,1,1,1,1,1,2,3,5,13];
const divs=n=>Array.from({length:n},(_,i)=>i+1).filter(d=>n%d===0);
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
const phi=n=>Array.from({length:n},(_,i)=>i+1).filter(k=>gcd(k,n)===1).length;
const prime=n=>n>1&&divs(n).length===2;
function modularGenus(n){
 const a=Array.from({length:n},(_,i)=>i);
 const mu=divs(n).filter(prime).reduce((m,p)=>m/p*(p+1),n);
 const e2=a.filter(x=>(x*x+1)%n===0).length;
 const e3=a.filter(x=>(x*x+x+1)%n===0).length;
 const cusps=divs(n).reduce((s,d)=>s+phi(gcd(d,n/d)),0);
 return (12+mu-3*e2-4*e3-6*cusps)/12;
}
ok(JSON.stringify(levels.map(modularGenus))===JSON.stringify(genus));
const poset=[...Array.from({length:19},(_,i)=>i+1),21,25,27,37,43,67,163].filter(n=>n%2);
ok(JSON.stringify(poset.filter(n=>modularGenus(n)>0))===JSON.stringify(levels));
ok(JSON.stringify(poset.filter(n=>poset.every(m=>m===n||m%n!==0)))===
   JSON.stringify([11,13,15,17,19,21,25,27,37,43,67,163]));
const sum=a=>a.reduce((s,n)=>s+n,0);
ok(sum(rational)===20 && cm.length===6);
const fullOrbits=sum(levels.map((n,i)=>n===15||n===21?1:(rational[i]+Number(cm.includes(n)))/2));
ok(fullOrbits===11 && (sum(rational)+cm.length)/2===13);
function classNumber(D){
 let h=0;
 for(let a=1;3*a*a<=-D;a++)for(let b=-a;b<=a;b++){
  const c=(b*b-D)/(4*a);
  if(Number.isInteger(c)&&c>=a&&((Math.abs(b)!==a&&a!==c)||b>=0)
    &&gcd(gcd(a,Math.abs(b)),c)===1)h++;
 }
 return h;
}
function excess(n){
 const isq=new Set(Array.from({length:(n-1)/2},(_,i)=>(i+1)**2%n));
 const chi=n===27?d=>d%3===1?1:d%3===2?-1:0:d=>isq.has(d)?1:-1;
 return sum(Array.from({length:n-1},(_,i)=>(n-i-1)*chi(i+1)));
}
ok(cm.every(n=>classNumber(-n)===1&&excess(n)===(n===27?9:n)));
ok(JSON.stringify(cm.filter(prime).map(n=>(n+1)/4))==="[3,5,11,17,41]");
const witnesses={"11":[18,4,9,19,6],"15":[10,12,9,16,7],"17":[2,4,9,19,39,15],"19":[38,4,8,19,39,14],"27":[10,12,9,16,39,15],"37":[34,12,9,17,39,14],"43":[42,20,9,18,37,14],"67":[34,4,9,19,39,78,31],"163":[196,117,16,119,129,149,52,78]};
for(const [h,a] of Object.entries(witnesses)){
 for(let i=0;i<a.length;i++){
  ok(!(a[i]>>i&1)&&a[i]<1<<a.length);
  for(let j=i+1;j<a.length;j++)ok((a[i]>>j&1)+(a[j]>>i&1)===1);
 }
 ok(hp(a)===Number(h));
}
const small=targets();
ok(JSON.stringify(Object.keys(small).map(Number))==="[11,15,17,19,27,37,43,67]");
for(const [h,a] of Object.entries(small))ok(a.length===witnesses[h].length);

const A15=[[3165,1,31070,1],[-18075,961,-935350,29791],[-675,1,-79650,1],[-3915,961,-113670,29791]];
const A21=[[-17235,1156,-435447,19652],[-1515,4,-23053,4],[2205,4,-3087,4],[-3675,1156,-44933,19652]];
function jden(row){
 const [a,b,c,d]=row.map(BigInt), u=4n*a**3n*d**2n,v=27n*c**2n*b**3n;
 let x=1728n*u,y=u+v;
 while(y)[x,y]=[y,x%y];
 const out=(u+v)/x;
 return Number(out<0n?-out:out);
}
ok(JSON.stringify(A15.map(jden))==="[32768,8,2,32]");
ok(JSON.stringify(A21.map(jden))==="[128,2097152,2,8]");

console.log('Verified genus, class number, rankings, j denominators, orbit data and tournament witnesses.');
