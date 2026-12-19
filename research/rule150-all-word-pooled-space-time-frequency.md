# Every Rule 150 word has an exact pooled space–time frequency

The [four-counter Rule 150 register](https://github.com/eliottcassidy2000/math/blob/6620345781124658926084f37b5ab9c9e64c2bd5/research/rule150-all-width-word-populations-four-counter-register.md) counts occurrences on any row. Here the observable is different from the frequency of rows on which a word appears. Keep every nonzero width-k window at every start, pool the first T rows, and take the fraction of that finite population occupied by a named word. For every nonzero finite seed and fixed k, these fractions converge along **all T**, not just dyadic endpoints, to computable values in Q(√5). Every word which occurs at all has positive limiting fraction. Its absolute pooled count is Θ(T^log₂(1+√5)).

## Exact dyadic summation

With the ordering v=(001,010,011,111), let T₀,T₁ be the digit maps of the previous note. Summing a complete dyadic block of 2^m rows beginning at 2^m q gives exactly S^m v(q), where S=T₀+T₁:

    S(a,b,c,d) = (a+b+c, b+2c+2d, b+2c, b).

The characteristic polynomial is (x−1)²(x²−2x−4). The eigenvalue 1 is semisimple: its eigenspace has free a and b with c=−b,d=b. Thus the minimal polynomial divides (x−1)(x²−2x−4). In particular every aligned dyadic word count obeys the exact third-order relation s_(m+3)=3s_(m+2)+2s_(m+1)−4s_m, whenever the block is measured at a fixed low-residue readout.

Put λ=1+√5 and μ=1−√5. Normalize the λ-eigenvector p by b=1. Then

    c = 1/(λ−2),  d = 1/λ,  a = (1+c)/(λ−1).

All seven coarse nonzero triple populations decoded from p are strictly positive, including 101 with population 1+c−a. The bottom three coordinates have an irreducible nonnegative transfer matrix, with positive left eigenvector at λ. Hence projection onto p is positive for every singleton row: its bottom three coordinates are nonnegative and their weighted sum b+2c+d is its positive weight. On its two complementary eigenspaces S^m grows by at most |μ|^m.

## No dyadic-endpoint restriction

For 2^K≤N<2^(K+1), partition [0,N) into its aligned binary blocks (at most one of each size 2^m). For such a block its high index q has at most K+1−m digits. The row weight of G_q is at most 3^popcount(q), by multiplying the binary factors, and all four coordinates are bounded by its weight. The non-λ error in the block is therefore O(3^(K+1−m)|μ|^m). Summing yields O(3^K), whereas the λ projection is at least a constant times λ^K from the initial full block and at most another constant times λ^K by the same geometric sum with λ>3. Thus the pooled counter vector is a positive scalar of order λ^K times p, with an error O(3^K).

For an arbitrary finite seed and width, fix the low scale H and low time residue r as in the four-counter proof. The readout map L_(r,w) counts occurrences of w. Each completed block of H rows applies the fixed linear functional L_w=Σ_r L_(r,w) to its high counter vector. The final incomplete block has weight O(3^K) because it includes at most H fixed readouts of a single high row. Consequently the limiting fraction of w is

    L_w(p) / Σ_(z ≠ 0^k) L_z(p),

with convergence error O(T^(log₂ 3−log₂ λ)) for fixed seed and width. Although the four-coordinate form of a readout can have negative coefficients, the same form on all seven triple populations has nonnegative coefficients. Any word that occurs once therefore has L_w(p)>0. For instance the limiting pooled width-three singleton fraction of 111 is d/(a+2b+3c+d) for the coordinates above. This is not its row-presence density, and does not estimate the stationary Rule 30 center.

## Replay

800 checks of exact block summation, the third-order recurrence, and the nondyadic prefix compiler.

```js
const T0=([a,b,c,d])=>[b+c,b+2n*c+d,0n,0n];
const T1=([a,b,c,d])=>[a,d,b+2n*c,b];
const plus=(x,y)=>x.map((v,i)=>v+y[i]);
const S=x=>plus(T0(x),T1(x));
function v(t){let x=[1n,1n,0n,0n];for(const a of t.toString(2))x=(a==="0"?T0:T1)(x);return x}
let checks=0;
for(let q=0;q<32;q++){
 let expected=v(q),previous=[];
 for(let e=0;e<=8;e++){
  let actual=[0n,0n,0n,0n];
  for(let j=0;j<2**e;j++)actual=plus(actual,v(q*2**e+j));
  if(String(actual)!==String(expected))throw Error([q,e]);
  previous.push(actual);
  if(e>=3&&actual.some((x,i)=>x!==3n*previous[e-1][i]+2n*previous[e-2][i]-4n*previous[e-3][i]))throw Error(["recurrence",q,e]);
  checks++;expected=S(expected);
 }
}
function prefix(N){
 if(!N)return [0n,0n,0n,0n];
 return plus(S(prefix(Math.floor(N/2))),N%2?T0(v(Math.floor(N/2))):[0n,0n,0n,0n]);
}
let accum=[0n,0n,0n,0n];
for(let N=1;N<=512;N++){accum=plus(accum,v(N-1));if(String(accum)!==String(prefix(N)))throw Error(N);checks++;}
console.log(checks);
```
