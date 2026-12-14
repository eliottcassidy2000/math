# Two-sided cold-sign entropy certificate for the 3·5·7·11 wheel

The [cold-sign transfer](https://github.com/eliottcassidy2000/math/blob/1acf2fdf48563df9f5c6b80799603b4f93dc9065/research/gilbreath_cold_sign_word_wheel_transfer_20261214.md) gives the uniform bound O((5/4)^j) for sign words of j step-two gap comparisons on actual consecutive primes above 11. Keeping the same wheel, the number N_j of sign words admitted by that wheel alone has growth base between **1.222 and 1.232**. In particular O(1.232^j) is a sharper unconditional upper bound for the actual-prime sign menu. The lower certificate is only a property of this finite wheel, not of all-prime admissibility or prime occurrences. This is separate from the [fixed-length consecutive-prime sieve](https://github.com/eliottcassidy2000/abstract-structures/blob/f3d9db951bec017b2f49c8e76e172a74c0f61db0/abstract-concepts/gilbreath-cold-step-two-consecutive-prime-sieve-tail.md).

## Certificate

Negating both residues interchanges the two signs but preserves path counts to a negation-invariant target. Fold the 230,400 states into 115,200 two-element orbits, **retaining edge multiplicity**. Any path from a specified representative lifts uniquely once its signed edges are specified. Thus maximum row sum is unchanged. Also N_j is between the maximum row sum and 230,400 times that sum, so it has the same exponential growth rate.

Let A be the folded integer transition matrix. Use outward-rounded propagation at each step:

    v↑_(t+1) = ceil(4 A v↑_t / 5)
    v↓_(t+1) = floor(4 A v↓_t / 5)

For the upper bound start with 2^34 ones (each coordinate equals 2^34); after 640 steps the maximum is 1,507,412. Induction gives the bound (5/4)^640·1,507,412/2^34 on the maximum number of paths from any state. This is strictly below 1.232^640; concatenate blocks for the uniform upper bound.

For the lower bound use 2^44 times the indicator of the listed orbital target set. After 640 steps every target-state coordinate is at least 13,183,089. Thus from every target state there are at least (5/4)^640·13,183,089/2^44 paths to the target set, strictly above 1.222^640. These paths can be concatenated independently from each ending state. The lower bound gives the growth rate, and padding a shorter final block by a prefix of an allowed 640-step return gives a uniform constant as well. Distinct paths from one fixed full state give distinct sign words; folding counts both signs even when they reach the same orbit.

## Exact replay

Numbers are integer arithmetic carried in binary64 within the explicit safe bound; the final rational comparisons use BigInt. The witness set below is fixed; no numerical spectral or optimization routine is part of verification.

```js


function certificate(W){
 const gcd=(a,b)=>b?gcd(b,a%b):a,R=Array.from({length:W},(_,i)=>i).filter(x=>gcd(x,W)===1),L=R.length,N=L*L;
 const IX=new Int32Array(W).fill(-1),E=new Int32Array(N),F=new Int32Array(N);
 R.forEach((x,i)=>IX[x]=i);
 for(let i=0;i<L;i++)for(let j=0;j<L;j++){const p=i*L+j,x=(2*W+2*R[j]-R[i])%W;const a=IX[(x+2)%W],b=IX[(x+W-2)%W];E[p]=a<0?-1:j*L+a;F[p]=b<0?-1:j*L+b;}

 const n=N/2, canon=x=>x<0?n:Math.min(x,N-1-x);
 const U=E.slice(0,n).map(canon),V=F.slice(0,n).map(canon);
 const target=[49063,49542,53873,54352,50989,52426,50026,50984,32228,32707,49544,50023,52430,52909,52912,53870,65898,66377,61087,60607,61086,39928,42323,42332,44248,40885,2406,2885,23088,59163,40886,41365,23089,23568,59646,60604,59164,59643,42809,42329,42808,34635,36072,37523,39918,36078,37515,60606,47621,48579,44256,46172,46179,47616,32710,33668,33672,34630,41368,42326,24531,64456,65414,65417,65896,63494,64452,24051,24530,23570,24049,54358,56753,52433,54349,48582,49061,23569,12988,13467,59644,41366,54354,54833,56763,59158,61572,63488,59168,61563,44258,47132,58202,58681,42328,54353,37043,39917,33677,37030,3372,5767,1925,2404,3,1440,1447,3363,1444,1923,476,1919,49066,50982,47142,49058,29350,33661,57241,58199,24050,54834,58204,59641,52911,53390,56761,58198];
 const check=x=>{if(!x)throw Error("certificate")};
 check(n===115200&&new Set(target).size===128&&target.every(i=>i>=0&&i<n));
 function run(up){
  const Q=2**(up?34:44);
  let w=new Float64Array(n+1),v=new Float64Array(n+1);
  if(up)w.fill(Q,0,n);else target.forEach(i=>w[i]=Q);
  for(let t=0;t<640;t++){
   for(let i=0;i<n;i++){
    const a=4*(w[U[i]]+w[V[i]])+(up?4:0);
    check(a<2**51);
    v[i]=Math.floor(a/5);
   }
   [w,v]=[v,w];
  }
  return up?w.reduce((a,b)=>Math.max(a,b),0):Math.min(...target.map(i=>w[i]));
 }
 const hi=run(true), lo=run(false);
 check(hi===1507412&&lo===13183089);
 check(BigInt(hi)*625n**640n < (1n<<34n)*616n**640n);
 check(BigInt(lo)*2500n**640n > (1n<<44n)*2444n**640n);
}
certificate(1155);
```

A fixed wheel can have exponentially many valid paths without delivering long runs on the prime tape. Neither endpoint of the interval is asserted sharp, and increasing the wheel changes the growth base as well as the sieve weights.
