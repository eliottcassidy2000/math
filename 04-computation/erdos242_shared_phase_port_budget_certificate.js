
const gcd=(a,b)=>b?gcd(b,a%b):a,prime=n=>{if(n<2)return false;for(let p=2;p*p<=n;p++)if(n%p===0)return false;return true;};
const D=210, qs=[];
function opt(q,F,inv){
 let S=new Set([1]),r=F;
 for(const p of [2,3,5,7])while(r%p===0){r/=p;for(const x of [...S]){S.add(x*p%q);S.add(x*inv[p]%q);}}
 const C=new Set();for(const s of S){C.add(q-s);C.add(q-(s*(4*F%q))%q);}
 return C.size;
}
for(let q=11;q<=5000;q+=4)if(prime(q)){
 const inv=new Uint16Array(q);inv[1]=1;for(let i=2;i<q;i++)inv[i]=q-(Math.floor(q/i)*inv[q%i])%q;
 const memo=new Map();const c=Array.from({length:D},(_,t)=>{const F=gcd((1+840*t+q)/4,44100);if(!memo.has(F))memo.set(F,opt(q,F,inv));return memo.get(F)});
 qs.push({q,c,a:c.map(z=>-Math.log1p(-z/(q-1)))});
}

const S=10n**15n,T=55;
function loglo(c,d){
 let x=1n,y=1n,z=0n;const a=BigInt(c),b=BigInt(d);
 for(let j=1;j<=T;j++){x*=a;y*=b;z+=S*x/(y*BigInt(j));}
 return z;
}
const logs=qs.map(o=>{const memo=new Map();return o.c.map(c=>{if(2*c>o.q-1)throw Error('not square bound');if(!memo.has(c))memo.set(c,loglo(c,o.q-1));return memo.get(c);});});
const probes=[[9000,6],[9500,9],[9750,13],[9900,21],[9950,30],[9980,49],[9990,74],[9995,112],[9998,254]];
let active=[],P=1n,R=Array(D).fill(1n),result=[],i=0;
function certificate(k,t){
 const Z=BigInt(D)*P*S,N=R.reduce((s,x)=>s+x,0n),lo=logs.map(v=>v.reduce((s,w,j)=>s+w*R[j],0n)),hi=lo.map(x=>x+BigInt(T+1)*N);
 const amin=active.reduce((a,j)=>a===null||lo[j]<a?lo[j]:a,null);
 const bmax=hi.reduce((a,b,j)=>active.includes(j)?a:(b>a?b:a),0n);
 const unique=amin!==null&&amin>bmax;
 hi.sort((a,b)=>a>b?-1:a<b?1:0);
 const value=Z-N*S,U=value-active.reduce((s,j)=>s+lo[j],0n)+hi.slice(0,k).reduce((a,b)=>a+b,0n);
 return {unique,lower:value*10_000n>=BigInt(t)*Z,upper:U*10_000n<BigInt(t)*Z,cover:Number(value*1_000_000_000_000n/Z)/1e12,tangent:Number(U*1_000_000_000_000n/Z)/1e12};
}
let pre={};
for(let k=0;k<=qs.length;k++){
 for(const [t,K] of probes){
  if(k===K-1)pre[t]=certificate(k,t);
  if(k===K){
   const z=certificate(k,t),b=pre[t];
   result.push({t,K,b,z,q:qs[active.at(-1)].q});
   if(!z.lower||!b.upper)throw Error(JSON.stringify(result.at(-1)));
  }
 }
 if(k===qs.length)break;
 let best=-1,gn=0n,gd=1n;
 for(let j=0;j<qs.length;j++)if(!active.includes(j)){const {c,q}=qs[j],d=BigInt(q-1),g=R.reduce((z,v,s)=>z+v*BigInt(c[s]),0n);if(g*gd>gn*d){gn=g;gd=d;best=j;}}
 active.push(best);const b=qs[best];P*=BigInt(b.q-1);for(let s=0;s<D;s++)R[s]*=BigInt(b.q-1-b.c[s]);
}
const N=R.reduce((s,x)=>s+x,0n),den=P*BigInt(D);
if((den-N)*1_000_000_000_000n/den!==999821072605n)throw Error('control');
console.log(JSON.stringify({result,selected:active.map(j=>qs[j].q)}));