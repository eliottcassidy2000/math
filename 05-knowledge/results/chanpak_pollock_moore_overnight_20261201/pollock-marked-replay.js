
const F=i=>(i**3n-i)/6n;
function qs(a){const x=a.map(BigInt);return [x.reduce((s,i)=>s+i,0n),x.reduce((s,i)=>s+i*i,0n),x.reduce((s,i)=>s+F(i),0n)];}
function check(a,b,z,w){const x=qs(a),y=qs(b);if(x[0]!==y[0]||x[1]!==y[1]||2n*x[2]+1n!==z||2n*y[2]+1n!==w)throw Error('arithmetic');}
check([1,3,3,3,6],[2,2,2,4,6],95n,97n);
for(const [k,a,b] of [[8n,[11,12,23,27,29],[12,16,18,22,34]],[14n,[41,69,100,103,109],[60,68,72,90,132]]])
 check(a,b,77n*2n**k+21n,80n*2n**k+23n);
for(let h=1n;h<=100n;h++){
 let a=1n;while((a+1n)**2n<=h)a++;
 let X,Y;
 for(let n=0;n<=90;n++,a++){
  let c=h-a*a;
  X=[-a-2n*c-2n,a-2n*c-2n,c-1n,-3n*c-1n,0n]; Y=X.map((x,i)=>x+[1n,1n,1n,-1n,-2n][i]);
  if(new Set([...X,...Y]).size===10)break;
 }
 let base=2n-[...X,...Y].reduce((x,y)=>x<y?x:y);
 if(base%2n)base++;
 let ht=t=>X.reduce((s,x)=>s+F(x+base+t),0n);
 for(let j=0n;j<=5n;j++){
  const u=ht(2n**(j+1n))-ht(0n),v=ht(3n**(j+1n))-ht(0n);
  if(u/2n**j%2n===0n||u%2n**j||v/3n**j%3n===0n||v%3n**j)throw Error('lift');
 }
}
console.log('Three marked overlaps and all local lift controls passed.');

function mod(a,p){return (a%p+p)%p;}
function bank(p){
 let inv=Array(p).fill(0);for(let a=1;a<p;a++)for(let b=1;b<p;b++)if(a*b%p===1)inv[a]=b;
 let res=[];
 for(let h=0;h<p;h++){
  const r=new Set();
  for(let a=0;a<p&&r.size<p;a++)for(let u=1;u<p&&r.size<p;u++){const x=u*u%p,y=mod((a*(a+1)-h)*inv[x],p);
   for(let t=0;t<p;t++){
    let X=[a,x-a-1,y-a-1,x+y-a,1].map(i=>mod(i+t,p));
    let K=mod(X.reduce((s,i)=>s+i*i*i-i,0)*inv[6%p],p);
    let der=mod(X.reduce((s,i)=>s+3*i*i-1,0),p);
    if(der)r.add(K);
   }}
  res.push(r.size);
 }
 return res;
}

function second(p){
 let inv6=1;while(6*inv6%p!==1)inv6++;
 let out=[];
 for(let h=0;h<p;h++){
  let seen=new Set();
  for(let a=0;a<p&&seen.size<p;a++){
   let c=mod(h-3*a*a-a,p);
   for(let t=0;t<p;t++){
    const X=[-2*a-c-3,2*a-2,a+2*c-1,2*a+3*c+1,0].map(x=>mod(x+t,p));
    if(mod(X.reduce((s,x)=>s+3*x*x-1,0),p))seen.add(mod(inv6*X.reduce((s,x)=>s+x*x*x-x,0),p));
   }
  }
  out.push([...Array(p).keys()].filter(r=>!seen.has(r)));
 }
 return out;
}

const primes=[5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97];
for(const p of primes){
 const ar=bank(p),br=second(p);
 if(p===5){if(ar.join()!=="3,5,5,5,5"||br[0].length)throw Error('bank 5');}
 else if(ar.some(k=>k!==p)||br.some(k=>k.length))throw Error('bank '+p);
}
function min5(start){
 const cats=new Map();
 function rec(a,z,s,q){
  if(z>33)return;
  if(a.length===5){cats.set([z,s,q].join(),[z,s,q]);return;}
  for(let i=a.at(-1)??start;i<=6;i++)rec([...a,i],z+Number(F(BigInt(i))),s+i,q+i*i);
 }
 rec([],0,0,0);
 return Math.min(...[...cats.values()].filter(([z,s,q])=>cats.has([z+1,s,q].join())).map(z=>z[0]));
}
function H7(a){
 let n=a.length, full=(1<<n)-1, d=new Int32Array(n*(full+1));for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let s=1;s<full;s++)for(let i=0;i<n;i++)if(d[s*n+i])for(let j=0;j<n;j++)if(!(s>>j&1)&&(a[i]>>j&1))d[(s|1<<j)*n+j]+=d[s*n+i];
 return d.slice(full*n).reduce((z,x)=>z+x,0);
}
for(let [a,x] of [[[50,124,121,113,96,64,1],25],[[86,20,120,115,96,67,2],65]]){
 if(H7(a)!==x)throw Error('starting board');a[0]^=1<<4;a[4]^=1;
 if(H7(a)!==x+2)throw Error('ending board');
}
if(min5(1)!==12||min5(2)!==32)throw Error('minimality');
console.log('Regular prime bank through 97, sharp unit minima and marked boards passed.');

check([1,1,3,3,3],[1,2,2,2,4],25n,27n);
check([2,2,4,4,4],[2,3,3,3,5],65n,67n);
const r5=new Set();
for(let a=0;a<5;a++)for(const x of [1,4])for(let t=0;t<5;t++){
 let y=mod(a*(a+1)*x,5);
 let X=[a,x-a-1,y-a-1,x+y-a,1].map(i=>mod(i+t,5));
 if(mod(X.reduce((s,i)=>s+3*i*i-1,0),5))r5.add(mod(X.reduce((s,i)=>s+i*i*i-i,0),5));
}
if([...r5].sort().join()!=="0,1,4")throw Error('which residues at 5');
for(let a=-9n;a<=9n;a++)for(let x=-9n;x<=9n;x++)for(let y=-4n;y<=4n;y++){
 const L=[a,x-a-1n,y-a-1n,x+y-a,1n];
 const R=L.map((z,i)=>z+[1n,1n,1n,-1n,-2n][i]);
 const l=qs(L),r=qs(R);
 if(l[0]!==r[0]||l[1]!==r[1]||r[2]-l[2]!==a*(a+1n)-x*y)throw Error('trace chart');
 const LL=[-2n*a-y-3n,2n*a-2n,a+2n*y-1n,2n*a+3n*y+1n,0n];
 const RR=LL.map((z,i)=>z+[1n,1n,2n,-1n,-3n][i]);
 const b=qs(LL),c=qs(RR);
 if(b[0]!==c[0]||b[1]!==c[1]||c[2]-b[2]!==3n*a*a+a+y)throw Error('second chart');
}
