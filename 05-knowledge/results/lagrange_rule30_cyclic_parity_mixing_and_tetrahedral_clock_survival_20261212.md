# Rule 30 mixes any fixed number of cyclic parity reads

For a uniformly random binary cycle of length m, let p_j be its weight parity after j Rule 30 steps, including p₀. For every fixed t, the joint vector (p₀,…,p_t) tends to the uniform law on t+1 bits, exponentially fast as m grows. The mechanism is a separate outer light-cone pair for each time. For the [shortest tetrahedral clocks](https://github.com/eliottcassidy2000/math/commit/d5a419596ace81ec9e2f0cc417ee6a220e44b84f), this says that the fraction remaining admissible for all of t updates tends to **2^(−t)** as the dyadic seam length grows. The order of limits matters: t is fixed here.

## An outer pair of sites distinguishes each time

On a finitely supported configuration on the line, let x_i^(j) be the j-th row. Because x_i XOR x_(i+1) terms cancel in the total, the parity at time j≥1 is the Boolean polynomial

    p_j = Σ_i x_i^(j−1) [1+x_(i+1)^(j−1)]   over F₂.

Each summand is supported in the window [i−j+1,i+j], of span 2j−1. Its quadratic monomial in the two extremes has coefficient one. The left extreme enters x_i^(j−1) with coefficient one by left permutivity; it is absent from the other factor. The right extreme is absent from the first factor, and its linear coefficient in x_(i+1)^(j−1) is one: an isolated bit at that site propagates along the extremal light-cone edge through the zero background. The two extremes appear together in only one translated summand at that span. Earlier parity polynomials have smaller span.

Consequently any nonzero linear combination of parity indices up through t is nonzero on some input with at most two ones in a window of 2t slots. For latest index j≥1, evaluate the four assignments at the endpoints of a pair separated by 2j−1; their mixed derivative equals one by the coefficient calculation. For latest index zero one isolated bit works. The all-zero input has zero parity in every row.

## Signed transfer and geometric decay

For a nonzero parity character use a de Bruijn matrix with states of 2t bits. Its two outgoing edges have weights ±1, evaluating the chosen parity combination at the stencil center in the corresponding 2t+1 bit window. The trace of its m-th power is exactly the sum of that character over labeled cyclic input words.

Put L=6t for t≥1. From *any* state, append 2t zeros, then a 2t-slot test word, then 2t zeros. Take either the all-zero test word or the nonzero witness above. Both paths have the same terminal state and opposite total signs: the prefix is common, the appended zeros contain every stencil center affected by the test, and outside it both configurations are zero. Thus at least two signed paths cancel within each row of the L-step matrix. Its absolute row-sum norm is at most 2^L−2. The absolute normalized trace at length m is therefore at most

    2^(2t) (1−2^(1−6t))^floor(m/(6t)).

The zero character has trace 2^m. Fourier inversion gives the asserted joint asymptotic (for t=0 parity is exactly uniform). On an odd-weight word at dyadic length the seam period is full. Rotation commutes with the dynamics, so dividing surviving and initial counts by m converts the result to shortest clocks without changing their ratio. This is a spatial finite-cycle law, not a statement about single-seed temporal parity or simultaneous growth of t with m.

## Exact second-update check

For dyadic m≥8 the number of labeled words odd at times 0,1,2 is

    [2^m + Tr(M₆^m) − Tr(M₇^m)]/8,

where the masks 6 and 7 indicate which times enter the parity character, with time zero the low bit. Their reciprocal characteristic polynomials det(I−zM) are

    M₆: 1−2z+2z³−4z⁴+4z⁵,
    M₇: 1−2z³+4z⁵.

The singleton and mixed time-0 terms cancel at dyadic m≥8: masks 4 and 5 have the respective time-1 polynomials of masks 2 and 3 times 1−2z³ or 1+2z³, and the additional cube-root traces vanish since 3 does not divide m. The traces for masks 2 and 3 agree at multiples of eight by the two-state calculation. This leaves only the displayed correction. At seam lengths 8 and 16 the exact survivor counts are respectively 48 and 8192 labeled words, or **6 and 512 clocks up to translation**. The former is 3/8 of the original odd clocks while the latter is 1/4, so exact independent thinning is not a finite-size rule.

The replay computes the transfer polynomials by integer Newton identities, checks literal cyclic counts, and verifies the outer pair through radius 30.

```js
const rule=(a,b,c)=>a^(b|c);
function matrices(t){
 const d=2*t,N=1<<d;
 return Array.from({length:1<<(t+1)},(_,s)=>Array.from({length:N},(_,q)=>{
  return [0,1].map(b=>{
   let row=Array.from({length:d+1},(_,j)=>((2*q+b)>>j)&1),z=0;
   for(let i=0;i<=t;i++){
    if(s>>i&1)z^=row[t-i];
    row=row.slice(2).map((x,k)=>rule(x,row[k+1],row[k]));
   }
   return [((2*q+b)&(N-1)),z?-1:1];
  });
 }));
}
function char(A){
 const N=A.length,T=[...Array(N)].map((_,i)=>Array.from({length:N},(_,j)=>BigInt(i===j)));
 let M=T,trace=[],c=[1n];
 for(let j=1;j<=N;j++){
  M=M.map(r=>{const U=Array(N).fill(0n);for(let i=0;i<N;i++)if(r[i])for(const [v,b] of A[i])U[v]+=r[i]*BigInt(b);return U;});
  trace.push(M.reduce((z,r,i)=>z+r[i],0n));
  const d=c.reduce((z,a,i)=>z+a*trace[j-i-1],0n);
  if(d%BigInt(j))throw Error('Newton');c.push(-d/BigInt(j));
 }
 while(c.length>1&&c.at(-1)===0n)c.pop();
 return c.map(Number);
}
function sequence(p,n){
 const v=[BigInt(p.length-1)];
 for(let j=1;j<=n;j++){
  let a=0n;
  for(let i=1;i<p.length&&i<j;i++)a+=BigInt(p[i])*v[j-i];
  if(j<p.length)a+=BigInt(j*p[j]);
  v.push(-a);
 }
 return v;
}

const P=matrices(2).map(char),seq=P.map(p=>sequence(p,64));
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
function cyclic(w,m){
 const M=(1<<m)-1,l=((w<<1)&M)|(w>>(m-1)),r=(w>>1)|((w&1)<<(m-1));return l^(w|r);
}
for(const m of [2,4,8,16]){
 const n=seq.reduce((x,v,i)=>x+(pc(i)%2?-v[m]:v[m]),0n)/8n;
 let q=0n;
 for(let w=0;w<1<<m;w++)if(pc(w)%2){
  const a=cyclic(w,m);if(pc(a)%2&&pc(cyclic(a,m))%2)q++;
 }
 if(q!==n)throw Error([m,q,n]);console.log({m,n:String(n)});
}
function parityVector(t,a,b){
 let r=Array(8*t+6).fill(0),z=0;r[3*t+1]=a;r[3*t+1+2*t-1]=b;
 for(let i=0;i<=t;i++){
  z|=(r.reduce((s,b)=>s^b,0)<<i);
  r=r.map((b,j)=>rule(r[j-1]??0,b,r[j+1]??0));
 }
 return z;
}
for(let t=1;t<=30;t++){
 const m=parityVector(t,1,0)^parityVector(t,0,1)^parityVector(t,1,1);
 if(m!==1<<t)throw Error('light-cone coefficient');
}
console.log({relativeCorrectionAt32:String((seq[6][32]-seq[7][32])/8n),verifiedRadii:30});
```
