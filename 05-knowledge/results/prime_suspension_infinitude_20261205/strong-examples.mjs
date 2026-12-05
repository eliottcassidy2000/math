// Enumerate exact divisor records and certify the shallow-layer inequality by rational logs.
const ps=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71];
const limit=10n**23n, scale=10n**25n;
const B=new Map;let total=0;
function add(n,i,a,d,v){
 total++;
 if(!B.has(d)||n<B.get(d).n)B.set(d,{n,v,d});
 if(i===ps.length)return;
 let x=n;const p=BigInt(ps[i]);
 for(let j=1;j<=a;j++){x*=p;if(x>limit)break;add(x,i+1,j,d*(j+1),[...v,j]);}
}
const ceil=(x,y)=>(x+y-1n)/y;
const logs=new Map;
function log(a,b=1){
 const key=a+','+b;if(logs.has(key))return logs.get(key);
 const x=BigInt(a-b),y=BigInt(a+b);
 let xd=x,yd=y,l=0n,h=0n;
 for(let k=1n;k<1200n;k+=2n){const n=2n*scale*xd,den=k*yd;l+=n/den;h+=ceil(n,den);xd*=x*x;yd*=y*y;}
 h+=ceil(2n*scale*xd*y*y,1201n*yd*(y*y-x*x));
 logs.set(key,[l,h]);return [l,h];
}
add(1n,0,100,1,[]);let R=0;
if(ps.reduce((a,b)=>a*BigInt(b),1n)<=limit)throw Error("prime table");
const records=[...B.values()].sort((a,b)=>a.n<b.n?-1:1).filter(o=>o.d>R&&(R=o.d));
const out=[];
for(const row of records){
 const {n,v,d}=row;const h=v.length;if(h<2||v[h-1]!==1||v[h-2]!==1)continue;
 const p=ps[h],loA=log(2)[0], hiB=log(p)[1];
 for(const [i,k] of v.entries())if(loA*log(ps[i])[0]>log(k+1,k)[1]*hiB){
   out.push([String(n),d,p,ps[i],k,ps[h-2]]);break;
 }
}
if(out.length!==122)throw Error("count");
console.log({testedProfiles:total,records:records.length,certifiedStrong:out.length,first:out.slice(0,4),last:out.slice(-3)});
