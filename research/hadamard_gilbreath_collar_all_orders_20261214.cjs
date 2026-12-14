const H=[0,6,14,24,32,42,50,56,60,62,66,72,80,90,92,102,104,114,122,132,134,144,146,156,164,174,182,192,200,210,212,216],Z=[-34,-28,-24,-18,-10,-6,224,234,240,242,246,252,254,260,266,270,276,284];
const Y=10000,S=1n<<160n,B=1<<Z.length,P=[];
for(let p=2;p<=Y;p++)if(P.every(q=>p%q))P.push(p);
const abs=x=>x>=0n?x:-x;
// Fixed-point lower bound for 2 arctanh(a/b), 0<=a/b<=1/3. 100 floors each lose <1, and omitted tail <1 scaled unit.
function L(a,b){let x=a,y=b,s=0n;for(let j=1n;j<=199n;j+=2n){s+=2n*S*x/(y*j);x*=a*a;y*=b*b;}return s;}
const l2=L(1n,3n),logs=[0n];
for(let n=1;n<=Y;n++){let e=0,u=1;while(2*u<=n){u*=2;e++;}logs[n]=BigInt(e)*l2+L(BigInt(n-u),BigInt(n+u));}
const D=Array.from({length:Y+1},()=>[]);
for(let m=1;m<=Y;m++){let a=logs.slice(Math.max(1,m-18),m+1).reverse();for(let c=1;c<=18&&c<m;c++){a=a.slice(1).map((x,j)=>x-a[j]);D[m][c]=a[0];}}
const sz=new Uint8Array(B),tot=Array(B).fill(0n),c=new Uint8Array(B),mod=(x,p)=>(x%p+p)%p;
for(let i=1;i<B;i++)sz[i]=1+sz[i&(i-1)];
for(const p of P.filter(p=>p<=318)){
 const R=new Set(H.map(x=>mod(x,p))),m=p-R.size, r=Z.map(x=>mod(x,p));
 let old=0;r.forEach((x,i)=>{if(R.has(x))old|=1<<i;});
 const grp=r.map(x=>r.reduce((s,y,i)=>s|(x===y?1<<i:0),0));
 for(let i=1;i<B;i++){
  if(i&old)continue;
  const j=i&(i-1),v=31-Math.clz32(i^j);
  const q=c[i]=c[j]+Number(!(grp[v]&j));
  if(q>=m)throw Error("inadmissible");
  if(sz[i]<2)continue;
  tot[i]+=((sz[i]-q)&1)?-D[m][q]:D[m][q];
 }
}
const out=[];
for(let k=2;k<=18;k++){
 let common=0n;for(const p of P.filter(p=>p>318))common+=D[p-32][k];
 // Each log integer has error < 1616 fixed-point units. Difference has l1-weight 2^k.
 const round=1616n*BigInt(P.length)*(1n<<BigInt(k));
 let f=1n;for(let j=2;j<=k-2;j++)f*=BigInt(j);
 const tail=(S*f)/(BigInt(Y-32-k)**BigInt(k-1))+1n;
 let pos=0,neg=0,uncertain=0;
 for(let i=1;i<B;i++)if(sz[i]===k){const x=tot[i]+common;if(x-round-tail>0n)pos++;else if(x+round<0n)neg++;else uncertain++;}
 out.push([k,pos,neg,uncertain]);
}
console.log(out);
if(out.some(x=>x[3])||out[0][1]!==14||out[1][1]!==76||out[2][1]!==344)throw Error('unresolved sign or cross-check failure');
if(JSON.stringify(out)!=="[[2,14,139,0],[3,76,740,0],[4,344,2716,0],[5,1226,7342,0],[6,3390,15174,0],[7,7180,24644,0],[8,12961,30797,0],[9,18366,30254,0],[10,19673,24085,0],[11,16592,15232,0],[12,10403,8161,0],[13,4818,3750,0],[14,1456,1604,0],[15,347,469,0],[16,53,100,0],[17,4,14,0],[18,0,1,0]]")throw Error('all-order census changed');
