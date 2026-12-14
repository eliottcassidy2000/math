const N=20000000, B=new Uint8Array(N+1),h=[],primes=[];
let last=0;
for(let i=3;i<=N;i+=2)if(!B[i]){
 if(last){h.push((i-last)/2);}
 primes.push(i);last=i;
 if(i*i<=N)for(let j=i*i;j<=N;j+=2*i)B[j]=1;
}
const n=h.length,pi=new Uint32Array(2*n+1);
function bit(i){return i<n?h[i]%2:i===n?2:h[2*n-i]%2;}
for(let i=1,j=0;i<pi.length;i++){const k=bit(i);while(j&&k!==bit(j))j=pi[j-1];if(k===bit(j))j++;pi[i]=j;}
const pal=[];for(let j=pi.at(-1);j;j=pi[j-1])pal.push(j);pal.reverse();
const exact=pal.filter(k=>{let v=h.slice(0,k);while(v.length){if(v[0]!==v.at(-1))return false;v=v.slice(1).map((a,i)=>Math.abs(a-v[i]));}return true;});
const result={primeBound:N,halfGaps:n,parity:pal.map(k=>[k,primes[k]]),exact:exact.map(k=>[k,primes[k]])};

function onset(w){
 const a=Uint8Array.from({length:w},(_,i)=>(h[i]+h[w-1-i])%2);
 for(let s=1;s<w;s*=2)for(let j=0;j<w;j++)if(j&s)a[j]^=a[j^s];
 for(let j=w-1;j>=0;j--)if(a[j])return {n:w,r:j+1,commonPossible:w-j-1};
 return {n:w,r:0,commonPossible:w};
}
result.onsets=[64,65,128,129,1024,1025,1000000,1000001,1048576,1048577].map(onset);
console.log(JSON.stringify(result));
