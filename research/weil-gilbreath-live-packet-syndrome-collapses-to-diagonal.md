# A dyadic packet syndrome is a short named diagonal

The [live-packet test](https://github.com/eliottcassidy2000/math/blob/4971ca816d0dc5af9ee8c3b280ce77df481b27be/research/gilbreath-prime-tape-live-packet-carry-test.md) keeps a fixed cutoff m in the zero-based gap edge, with certified binary suffix of width W. Here W is a power of two. Write b_i=(p_i−1)/2 mod 2 at the starting prime index i, and S for the backward shift. Its j-th suffix bit is a_j=(1+S)^(m+1+j)b_i, for 0≤j<W. The coefficient of z^t in the prefix-XOR test polynomial Σ a_j(1+z)^j is **one parity read**, not a sum of W separate suffix reads:

    s_t = S^(W−1−t) (1+S)^(m+1+t) b_i,   0≤t<W.

Indeed over F₂ the polynomial Σ_(j<W) y^j equals (1+y)^(W−1). Take its t-th Hasse derivative, then multiply by y^t; every binomial coefficient in row W−1 is odd. Substitute y=1+S to get the formula. This applies to any binary tape. The constant boundary template c+r z^(W−1), expressed in the original suffix basis, requires s_0=c⊕r and s_t=r for 1≤t<T. At c=r=1 this recovers the published packet congruence. It preserves the named cutoff and the phase of the read.

## The genuinely incoming condition is a separate conditional word

On following prefix i+s, the parity at the same cutoff is (1+S)^(m+1)b_(i+s). For s=1,…,T these equations are unit-lower-triangular in the *future* T bits: the newest bit has coefficient one and is absent from all preceding equations. For any old prefix and any prescribed incoming parity trace there is exactly one future bit word satisfying it. Thus under independent fair bits the conditional cost of the incoming parity trace is exactly 2^(-T), even conditioned on any initial suffix syndrome. This does not prove that actual consecutive prime endings realize that word at that frequency. Nor does parity certify the integer carry unless the relevant cutoff is in the certified binary band; the replay checks it from the adaptively certified integer right edge.

## Actual consecutive primes through 2,000,000

For durations 1,2,4,8 the (1,1) counts are:
```
 W    starts     initial suffix passes       both tests pass
 64   148796     74059,37214,9366,573         37046,9335,610,2
256   148412     73872,37124,9338,570         37173,9353,584,4
512   147900     73608,36998,9309,568         37045,9304,594,4
```
The code also reproduced every entry of the three-width result through 200,000, with no failed initial binary-band check in either run. Different widths can identify overlapping locations. These are finite counts; the remaining arithmetic target is a bound on the prescribed future prime-ending word jointly with actual integer cutoff control. The formula alone does not predict the next gap or give a uniform run estimate.

The [sparse actual-prime edge](https://github.com/eliottcassidy2000/math/blob/1bd2b43bdf9c5d36cdfc697c13b749e00297d024/research/weil-gilbreath-sparse-binary-tail-apices-hundred-million.md) supplies the exact integer band. The [same-address descent rule](https://github.com/eliottcassidy2000/math/commit/a579ec3cc517e62d9434e9a25160ad2f9de0dbdf) motivates binding the old and future reads to one cutoff. [Hasse-mark interpolation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/bfc7ad1f38045594ec91cdf5cd5a847f7bcc51e4/sources/heraclitus-project11-ferrers-confluent-rank-and-diagonal-charts-20261215.md) gives the analogous distinction between selected coefficients and fixed-grid rank.

### Replay
```js
function scan(N){
 const sieve=new Uint8Array(N+1),P=[];for(let i=2;i<=N;i++)if(!sieve[i]){P.push(i);if(i*i<=N)for(let j=i*i;j<=N;j+=i)sieve[j]=1;}
 const R=[];let H=32,hot=0;const parity=(i,d)=>{let q=0;for(let s=d;;s=(s-1)&d){q^=(P[i-s]>>1)&1;if(!s)return q;}};
 const specs=[64,256,512].map(W=>({W,n:0,ok:[0,0,0,0],joint:[0,0,0,0],pend:[],notBinary:0})),Ts=[1,2,4,8];
 for(let i=2;i<P.length;i++){
  let x=P[i]-P[i-1],d=1,newH=32,newhot=0,last=i-2;
  const mark=()=>{R[d]=x;if(x>2){newH=Math.max(newH,d);newhot=d;}};
  for(;d<=H&&d<=last;d++){const a=R[d];mark();x=Math.abs(a-x);}
  let skip=false;for(;d<=last;d++){if(x<=2){skip=true;break;}const a=2*parity(i-1,d);mark();x=Math.abs(a-x);}
  if(!skip)mark();if(x>2)throw Error("apex");H=newH;hot=newhot;
  for(const k of specs){
   k.pend=k.pend.filter(p=>{p.age++;const d=p.m+1;const val=d<=H?R[d]:2*parity(i,d);if(val!==2)return false;const t=Ts.indexOf(p.age);if(t>=0)k.joint[t]++;return p.age<p.max;});
   const L=i-1;if(L<2*k.W||i+8>=P.length)continue;const m=L-k.W;if(hot>=m+1){k.notBinary++;continue;}
   k.n++;let max=0;
   for(let t=0;t<8;t++){if(parity(i-k.W+1+t,m+1+t)!==(t>0?1:0))break;const j=Ts.indexOf(t+1);if(j>=0){max=t+1;k.ok[j]++;}}
   if(max)k.pend.push({m,age:0,max});
  }
 }
 return specs.map(({pend,...r})=>r);
}
console.log(scan(200000),scan(2000000));
```
