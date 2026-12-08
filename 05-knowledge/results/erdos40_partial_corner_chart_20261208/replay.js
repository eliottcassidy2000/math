const mod=(x,p)=>(x%p+p)%p;
function cap(A,M){
 let counts=new Map(),r=0;
 for(let i=0;i<A.length;i++)for(let j=i;j<A.length;j++){
  const s=M?A[i].map((x,k)=>mod(x+A[j][k],M)).join(','):A[i]+A[j];
  const n=(counts.get(s)??0)+1;if(n>r)r=n;counts.set(s,n);
 }
 return r;
}
const p=11,D=new Set([0,1,3]),B=new Set([0,1,3]),raw=[],thin=[];
for(let x=0;x<p;x++)for(let y=0;y<p;y++)for(let z=0;z<p;z++){
 if(!D.has(mod(x+y+z,p)))continue;
 const v=[x,mod(x*x,p),y,mod(y*y,p),z,mod(z*z,p)];
 raw.push(v);if(B.has(mod(x-y,p)))thin.push(v);
}
const lift=v=>1+v.reduce((s,x,i)=>s+x*(2*p-1)**i,0);
if(cap(raw,p)!==3||cap(thin,p)!==2||cap(thin.map(lift))!==2||thin.length!==99)throw Error('checksum test');
console.log({raw:raw.length,filtered:thin.length,capRaw:3,capFiltered:2});
const m=(a,b)=>mod(a%3*(b%3)+2*(a/3|0)*(b/3|0),3)+3*mod(a%3*(b/3|0)+(a/3|0)*(b%3),3);
const enc=(x,v)=>(x%3)+5*(v%3)+25*(x/3|0)+125*(v/3|0);
let A=[],old=[];
for(let y=0;y<9;y++)for(let x=0;x<9;x++){
 const c=y===1?3:1, X=enc(x,m(c,m(x,x))),Y=enc(y,m(y,y));
 A.push(X+625*Y);if(!y)old.push(enc(x,m(x,x)));
}
const found=A.filter(x=>x<625);
if(String(found)!==String(old)||cap(A)!==2||A.filter(a=>a<15625).length!==27)throw Error('bridge test');
console.log({unchangedPrefix:old.length,midpoint:27,full:A.length,cap:2});
