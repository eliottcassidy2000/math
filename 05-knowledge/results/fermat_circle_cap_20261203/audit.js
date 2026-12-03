
function isqrt(n){if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}
function corn(p,t){let u=p,v=t%p;while(v*v>p){[u,v]=[v,u%v]}const z=p-v*v;let w=isqrt(z);if(w*w!==z)throw Error("corn");return [v,w]}
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const abs=x=>x<0n?-x:x;
for(const [n,p] of [[5,641n],[6,274177n],[7,59649589127497217n],[8,1238926361552897n]]) {
const M=1n<<(1n<<BigInt(n-1)),N=M*M+1n;
if(N%p!==0n)throw Error("factor");let [a,b]=corn(p,M);let [x,y]=mul([M,1n],[a,-b]);if(x%p||y%p){[x,y]=mul([M,1n],[a,b]);if(x%p||y%p)throw Error("gaussian div");b=-b}
const [A,B]=mul([a,-b],[x/p,y/p]).map(abs);if(A*A+B*B!==N)throw Error("square");console.log({n,witness:[A.toString(),B.toString()],normal:[a.toString(),b.toString()]});
}

const assert=(b,msg)=>{if(!b)throw Error(msg)};
function expmod(a,e,m){let r=1n;while(e){if(e&1n)r=r*a%m;a=a*a%m;e>>=1n}return r}
function v2(x){let t=0;while(!(x&1n)){x>>=1n;t++}return t}
for(let n=0;n<=12;n++){const N=(1n<<(1n<<BigInt(n)))+1n;const r=expmod(3n,(N-1n)/2n,N);if(n>=1)assert((n<=4)===(r===N-1n),"Pepin");}
for(let n=1;n<=5;n++){
  const M=1n<<(1n<<BigInt(n-1)),N=M*M+1n;
  const circles=[];
  for(let x=2n;x<M;x+=2n){
    let y=isqrt(N-x*x);if(y*y!==N-x*x||y===1n)continue;
    const s=v2(x);assert(x*x>=2n*M,"leg lower bound");assert(v2(y*y-1n)===2*s,"valuation");assert((x>>BigInt(s))>1n,"power of two");circles.push([String(x),String(y)]);
  }
  console.log({n,circles});
}


const T=840, U=3271;
const primes=[3,5,7,11,13,17,19,23,29,31,37,41,43,59,67,71,83,97,103,173,197,227,233,251,257,673];
const data=primes.map(p=>{
  let x=2;for(let i=1;i<5;i++)x=x*x%p;
  const seq=[x];let y=x*x%p;while(y!==x&&seq.length<=T){seq.push(y);y=y*y%p}
  if(y!==x||T%seq.length)throw Error("invalid cycle "+p);
  const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
  return {p,seq,sq};
});
function cases(u){const out=[];for(let j=0;j<T;j++)if(data.every(({p,seq,sq})=>sq[((2*u*seq[j%seq.length]+1-u*u)%p+p)%p]))out.push(j);return out;}
let r=[];for(let u=1;u<=U;u++)if(cases(u).length)r.push([u,cases(u)]);
if(r.length||String(cases(3272))!=="0,420")throw Error("cap certificate");console.log({emptyCap:U,firstAllowedOffset:3272,phases:cases(3272)});
