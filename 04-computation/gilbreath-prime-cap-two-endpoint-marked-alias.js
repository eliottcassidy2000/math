
const assert=require("node:assert/strict");
function D(x){return x.slice(1).map((y,i)=>Math.abs(y-x[i]));}
function iterate(x,n){for(let i=0;i<n;i++)x=D(x);return x;}
function gcd(a,b){return b?gcd(b,a%b):Math.abs(a);}
function screens(x,t){const out=[];for(let i=0;i+t<x.length;i++){
 let g=0,l=Infinity,u=-Infinity,c=0;
 for(let j=0;j<=t;j++){const a=x[i+j];g=gcd(g,a-x[i]);l=Math.min(l,a);u=Math.max(u,a);if((j&t)===j)c^=a;}
 if(!g){out.push([0]);continue;}
 const s=[];for(let a=c&(g&-g)?g:0;a<=u-l;a+=2*g)s.push(a);out.push(s);
}return out;}
function isprime(n){if(n<2)return false;for(let i=2;i*i<=n;i++)if(n%i===0)return false;return true;}
const primes=[
 [1726913,1726919,1726927,1726931,1726937,1726939,1726943,1726951,1726957],
 [3427111,3427121,3427129,3427141,3427147,3427157,3427169,3427181,3427187]
];
const xs=primes.map(p=>{for(let i=0;i<p.length;i++){assert(isprime(p[i]));if(i)for(let j=p[i-1]+1;j<p[i];j++)assert(!isprime(j));}return p.slice(1).map((x,i)=>(x-p[i])/2);});
assert.deepEqual(xs[0].map(x=>x&1),xs[1].map(x=>x&1));
assert.deepEqual(xs.map(x=>iterate(x,3)),[[0,0,0,0,0],[0,0,0,0,2]]);
assert.deepEqual(xs.map(x=>iterate(x,7)[0]),[0,2]);
for(const x of xs)for(let t=3;t<x.length;t++)assert(screens(x,t).every(y=>y.join()==="0,2"));
for(let m=2;m<=8;m++)for(let a=0;a<2;a++)for(let b=0;b<2;b++){
 const T=2**m,x=Array.from({length:T+4},(_,j)=>[3,1,4,2][j%4]);x[0]-=2*a;x[x.length-1]+=2*b;
 const y=iterate(x,3);assert.deepEqual(y,[2*a,...Array(T-1).fill(0),2*b]);
 assert.deepEqual(iterate(y,T-1),[2*a,2*b]);assert.equal(iterate(y,T)[0],2*(a^b));
 const u=0;for(let i=0;i+3<x.length;i++){
  assert.deepEqual(screens(x.slice(i,i+4),3),[[0,2]]);
  assert.deepEqual([Math.min(...x.slice(i,i+4)),Math.max(...x.slice(i,i+4))],[1,4]);
 }
}
console.log({windows:xs,modelChecks:28});
