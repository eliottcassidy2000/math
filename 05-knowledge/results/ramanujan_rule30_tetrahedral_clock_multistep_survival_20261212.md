# Rule 30 preserves tetrahedral clocks for about one half per tested step

**Result.** For a fixed-tag tetrahedral clock with dyadic seam length m and odd seam parity, evolve the seam word by cyclic Rule 30, keeping the tags fixed. The fraction of input clocks that are admissible at every step 0 through t is
    2^(−t)(1+o(1))
uniformly for t≤(1/2−ε) log₂ m at any fixed ε>0. This extends [Lagrange's exact one-step survival](https://github.com/eliottcassidy2000/math/commit/d5a419596ace81ec9e2f0cc417ee6a220e44b84f). The signs are not exactly independent: two-step survivors at seam lengths 8, 16 and 32 number 48, 8,192 and 536,887,296 *words*, respectively, before dividing by the seam length to count clock classes. This counts input clocks, not distinct images.

## A nonzero extremal monomial at every time

Write f_s for the rule's s-step bit at the origin as a multilinear Boolean polynomial over F₂, in variables x_(−s),…,x_s; the update is left XOR (center OR right), as in [Wolfram's elementary cellular automata](https://doi.org/10.1103/RevModPhys.55.601). The leftmost variable x_(−s) appears only in the linear term x_(−s), by left permutativity. The rightmost variable is also essential. In fact its Boolean derivative in f_s is the product of its derivative in the right predecessor and one plus the center predecessor. By induction choose inputs making the first factor one. The center predecessor's far-left variable appears linearly and is absent from the right predecessor, so it can be chosen to make the other factor one.

For s≥1, the product of the center and right predecessors therefore supplies a monomial containing both x_(−s+1) and x_s. No other term cancels it: the left predecessor cannot reach x_s, and the linear center or right predecessor cannot reach both endpoints. Its span is 2s−1, the largest possible for any nonlinear monomial since x_(−s) is isolated. For a ring with m≥4t, after summing f_s over all cyclic shifts this monomial still occurs: the missing arc complementary to that support interval is strictly longer than the span, so the orientation of the supporting interval is unique, and the prescribed two extreme coordinates fix the translating start. The parity sums for times smaller than s have strictly smaller nonlinear spans. Thus in any nonzero linear combination of the time-0 through time-t parity bits, the latest time s≥1 leaves a monomial of span 2s−1. Choose one maximal by inclusion; no larger support can cancel its coefficient when fixing variables outside it. If only time zero is selected, the character is already exactly balanced.

## Exponential suppression of every parity character

Take floor(m/(4t)) widely spaced translates of that maximal monomial. Their supports are separated on the circle by more than the span of any nonlinear monomial in the chosen parity combination. Fix all other bits. No term touches two selected supports, so the conditional signed expectation factors. On each support the full-support coefficient is one by maximality, even after fixing the other bits. The conditional function there is therefore nonconstant. On at most 2t fair bits, its signed expectation has magnitude at most 1−2^(1−2t). Consequently every nontrivial parity character has expectation in absolute value at most
    (1−2^(1−2t))^floor(m/(4t)).
Fourier inversion on the t+1 parity bits gives as an explicit relative error bound
    | fraction / 2^(−t) − 1 |
      ≤ (2^(t+1)−1) (1−2^(1−2t))^floor(m/(4t)).
Here initial odd parity has probability exactly 1/2, and the desired event selects all parities odd. For dyadic m odd parity also forces least period m, so each input clock modulo rotation has exactly m word representatives. The ratio is unchanged by quotienting. The bound tends uniformly to zero in the stated logarithmic range. It does not assert independence along a single infinite space-time trajectory or describe survival at times much larger than log m.

## An exact two-step matrix dictionary

Let P_j be the weight parity at time j. For e=0,…,7 use the three bits of e as Fourier signs on (P₀,P₁,P₂). The signed sum of cyclic words is the trace of the e-th 16-state matrix to the m-th power. A state is a four-bit suffix; append one bit, shift, and sign the transition by the chosen three local time bits of the resulting five-bit window. The reversed characteristic polynomials det(I−zA_e), for e in increasing order, are
    1−2z,
    1,
    1−2z+2z²,
    1−2z²,
    1−2z+2z²−2z³+4z⁴−4z⁵,
    1−2z²+2z³−4z⁵,
    1−2z+2z³−4z⁴+4z⁵,
    1−2z³+4z⁵.
Zeros in the ordinary characteristic polynomial are omitted by using the reversed form. The exact number odd at all three times is 1/8 of the signed combination of those traces with signs (−1)^popcount(e). Newton identities or the replay compute the polynomials from the first sixteen traces per matrix. The replay also compares the joint counts through three steps to literal evolution at m=2,4,8,16. This is a finite dynamical read of the [fixed-tag seam clocks](https://github.com/eliottcassidy2000/math/commit/cd3b3b1d2c96987e203e3daf3aaac4e06be36269), not a global theorem about the single-seed Rule 30 center.

```js
const pc=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
const rule=(x,n)=>{const M=(1<<n)-1,l=((x<<1)&M)|(x>>(n-1)),r=(x>>1)|((x&1)<<(n-1));return l^(x|r);};
function lit(n,t){
 const A=Array(1<<(t+1)).fill(0);for(let x=0;x<1<<n;x++){
  let k=0,y=x;for(let j=0;j<=t;j++){k|=(pc(y)&1)<<j;y=rule(y,n);}A[k]++;
 }return A;
}
function sign(t,w,mask){
 let bits=Array.from({length:2*t+1},(_,i)=>(w>>i)&1),k=0;
 for(let i=0;i<=t;i++){k^=bits[t-i]&((mask>>i)&1);bits=bits.slice(1,-1).map((b,j)=>bits[j]^(b|bits[j+2]));}
 return k?-1n:1n;
}
function transfer(n,t){
 const N=1<<(2*t),R=[];
 for(let mask=0;mask<1<<(t+1);mask++){
  const S=Array.from({length:2*N},(_,w)=>sign(t,w,mask)),M=N-1;
  let tr=0n;
  for(let start=0;start<N;start++){
   let a=Array(N).fill(0n);a[start]=1n;
   for(let j=0;j<n;j++){
    const b=Array(N).fill(0n);
    for(let w=0;w<N;w++)if(a[w])for(let v=0;v<2;v++){const u=2*w+v;b[u&M]+=a[w]*S[u];}
    a=b;
   }
   tr+=a[start];
  }
  R.push(tr);
 }
 return R.map((_,w)=>R.reduce((s,v,i)=>s+((pc(i&w)&1)?-v:v),0n)/BigInt(R.length));
}
for(const [n,t] of [[2,3],[4,3],[8,3],[16,3],[32,2],[64,2],[128,2]]){
 const z=transfer(n,t);if(n<=16&&String(z)!==String(lit(n,t)))throw Error('trace');
 console.log(n,t,z.at(-1).toString(),z.map(x=>x.toString()));
}
```
