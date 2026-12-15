# Narrow fixed-cut parity versus integer carry through 200,000

Using the [arbitrary-width short syndrome](https://github.com/eliottcassidy2000/math/blob/b358e33a4013ffd67d27f8a58db00b30d1ae4355/research/weil-gilbreath-arbitrary-width-packet-aligned-blocks.md), we compared two guards for the constant (1,1) trace at the same cutoff: odd half-height versus half-height exactly 1. The old suffix must already be certified binary, the initial edge at least twice the chosen width, and eight subsequent genuine primes must be in the sieve. At widths 16,32,64,127,128,129 there were **no additional parity-only passes** for any of the four durations 1,2,4,8. At eight steps, the suffix-only pass counts were 79,79,79,72,79,78 and the joint counts were 0,0,0,1,2,0. None failed the initial binary-suffix condition. This is a fixed-width finite cohort, not a safety rule for moving cuts or a claim that the prime gap is bounded. The [known moving-cut counterexample](https://github.com/eliottcassidy2000/abstract-structures/blob/1a1b51a52ad370574e8705386062e029b10d3af0/abstract-concepts/gilbreath-two-boundary-trace-pascal-and-integral-carry.md) and the [hot-carry endpoint certificate](https://github.com/eliottcassidy2000/math/blob/cdee6d3394b8ad95902b9cd79968ecd8b410ef91/research/fermat-gilbreath-hot-carry-frontier-certificate-20261215.md) show why the placement and exact guard still matter.

```js
function scan(N){
 const sieve=new Uint8Array(N+1),P=[];for(let i=2;i<=N;i++)if(!sieve[i]){P.push(i);if(i*i<=N)for(let j=i*i;j<=N;j+=i)sieve[j]=1;}
 const R=[];let H=32,hot=0;const parity=(i,d)=>{let q=0;for(let s=d;;s=(s-1)&d){q^=(P[i-s]>>1)&1;if(!s)return q;}};
 const specs=[16,32,64,127,128,129].map(W=>({W,n:0,ok:[0,0,0,0],joint:[0,0,0,0],parityJoint:[0,0,0,0],pend:[],notBinary:0})),Ts=[1,2,4,8];
 for(let i=2;i<P.length;i++){
  let x=P[i]-P[i-1],d=1,newH=32,newhot=0,last=i-2;
  const mark=()=>{R[d]=x;if(x>2){newH=Math.max(newH,d);newhot=d;}};
  for(;d<=H&&d<=last;d++){const a=R[d];mark();x=Math.abs(a-x);}
  let skip=false;for(;d<=last;d++){if(x<=2){skip=true;break;}const a=2*parity(i-1,d);mark();x=Math.abs(a-x);}
  if(!skip)mark();if(x>2)throw Error("apex");H=newH;hot=newhot;
  for(const k of specs){
   k.pend=k.pend.filter(p=>{p.age++;const d=p.m+1;const val=d<=H?R[d]:2*parity(i,d);if((val&2)===0)return false; p.hot=p.hot||val!==2; const t=Ts.indexOf(p.age);if(t>=0){k.parityJoint[t]++;if(!p.hot)k.joint[t]++;}return p.age<p.max;});
   const L=i-1;if(L<2*k.W||i+8>=P.length)continue;const m=L-k.W;if(hot>=m+1){k.notBinary++;continue;}
   k.n++;let max=0;
   for(let t=0;t<8;t++){let bit=0, a=0; for(let L=2**Math.floor(Math.log2(k.W));L;L=L>>1){if(!(k.W&L))continue;const r=t%L,u=t-r;if((u&a)===u)bit^=parity(i-L+1+r,m+1+a+r);a+=L;}const end=((t&(k.W-1))===t?1:0)^(t===0?1:0);if(bit!==end)break;const j=Ts.indexOf(t+1);if(j>=0){max=t+1;k.ok[j]++;}}
   if(max)k.pend.push({m,age:0,max});
  }
 }
 return specs.map(({pend,...r})=>r);
}


console.log(scan(200000));
```
