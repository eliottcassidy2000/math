import assert from 'node:assert/strict';
const N=([x,y])=>x*x+y*y, mul=([x,y],[u,v])=>[x*u-y*v,x*v+y*u], cj=([x,y])=>[x,-y];
const B=n=>BigInt(n), abs=n=>n<0n?-n:n, pair=z=>z.map(abs).sort((a,b)=>a<b?-1:a>b?1:0);
const gcd=(a,b)=>b?gcd(b,a%b):abs(a);
function fac(n){let out=[];for(let p=2n;p*p<=n;p+=(p===2n?1n:2n))while(n%p===0n){n/=p;out.push(p);}if(n>1n)out.push(n);return out;}
function div([x,y],z){let [u,v]=mul([x,y],cj(z)),q=N(z);if(u%q===0n&&v%q===0n)return [u/q,v/q];}
function split(z){let out=[];for(let p of fac(N(z))){
 if(p===2n){out.push([1n,1n]);z=div(z,[1n,1n]);continue;}
 let f;for(let a=1n;a*a*2n<=p&&!f;a++){let b=B(Math.floor(Math.sqrt(Number(p-a*a))));if(a*a+b*b!==p)continue;for(let t of [[a,b],[a,-b]])if(div(z,t)){f=t;break;}}
 assert(f);out.push(f);z=div(z,f);
}assert(N(z)===1n);return [out,z];}
const visits=[];
let X=1n,Y=1n;
for(let j=0;j<=8;j++){
 const d=(Y-1n)/2n,n=d*(d+1n)/2n,g=[(d+2n)/2n,d/2n],h=[d,1n];
 assert.deepEqual(mul(g,h),[n,n+1n]);if(j)assert.deepEqual(pair(mul(cj(g),h)),[n-d-1n,n+d]);
 assert.equal(gcd(N(g),N(h)),j%3===1?5n:1n);
 assert.equal(gcd(n-d-1n,n+d),j%3===1?5n:1n);
 visits.push([n,g,h,fac(N(g)),fac(N(h))]);[X,Y]=[3n*X+4n*Y,2n*X+3n*Y];
}
function cube(gf,hf,unit){const all=[...gf,...hf],k=all.length-1,results=[];
 for(let m=0;m<2**k;m++){
  let z=all.reduce((v,c,j)=>mul(v,(m>>j&1)?cj(c):c),unit);
  assert.equal(gcd(...z),1n);assert.equal(N(z),all.reduce((acc,f)=>acc*N(f),1n));
  results.push([pair(z),pair(mul(z,z))]);
 }assert.equal(new Set(results.map(r=>r[1].join())).size,2**k);
 return results;
}
const g6=[[1n,-14n],[-552n,637n]],h6=[[1n,-6n],[452n,2713n]];
assert.deepEqual(g6.reduce(mul),visits[6][1]);assert.deepEqual(h6.reduce(mul),visits[6][2]);
const r6=cube(g6,h6,[1n,0n]);
assert.deepEqual(r6[3][0],[139938084n,139971545n]);
let [gf,ug]=split(visits[8][1]),[hf,uh]=split(visits[8][2]), r8=cube(gf,hf,mul(ug,uh));
assert.deepEqual(r8[15][0],[161507166995n,161508303684n]);
console.log(JSON.stringify({visits,gf,hf,ug,uh,r6,h8:visits[8][0]**2n+(visits[8][0]+1n)**2n,r8:r8.length},(_,v)=>typeof v==='bigint'?v.toString():v,2));