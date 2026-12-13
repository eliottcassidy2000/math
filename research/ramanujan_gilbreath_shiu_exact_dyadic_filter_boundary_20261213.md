# Exactly which dyadic parity reads follow from two-color prime strings?

The [vertical-wall note](https://github.com/eliottcassidy2000/math/commit/f54436c9963e445f8d31c23729ca443e73ae140d) identifies the right arithmetic input for infinitely many odd ticks. Its displayed identity for half-gap parity needs an index correction: the parity is the **shift of the binomial transform**, not its difference. The corridor consequence survives. For larger strides this distinction separates a particular valid phase from block XORs that need stronger arithmetic.

## Corrected identity, terminal phase, and the block counterexample

Work over F₂. Let E be forward shift, Δ=1+E, and T the binomial transform. It satisfies T²=1 and T E=(1+E)T. For a fixed column i, let c_i(n)=(q_(i+n)−1)/2 mod 2, with q_n the consecutive odd primes. The half-gap parity input is Δ c_i, and the vertical trace is
```
b_i(t) = (T Δ c_i)(t) = (E T c_i)(t) = (T c_i)(t+1).
```
This can also be checked at time zero: b_i(0)=c_i(0)+c_i(1).

If P is a power of two and a(n)=c_i(Pn), Lucas gives
```
b_i(Pj+P−1) = (T a)(j+1).
```
The sampled colors have arbitrarily late homogeneous runs of either color, of arbitrarily large length, by [Shiu's theorem on strings of congruent primes](https://academic.oup.com/jlms/article-abstract/61/2/359/870705). Thus a is not eventually periodic. The binomial transform preserves rational generating series in both directions (its generating substitution is z/(1+z)), so it preserves eventual periodicity in both directions over F₂. The terminal phase above is not eventually periodic. In particular P=1 gives infinitely many odd ticks in every fixed prime column, which is the input the binary-wall retirement needs. The result is not eventual binary height.

At P=2, the XOR of *both* phases is T(c_i(2·+1)+E c_i(2·)). A synthetic tape with c_i(2j)=a(j) and c_i(2j+1)=a(j+1) makes this XOR zero identically while retaining the two arbitrarily long run properties. This is a counterexample to deriving the block-XOR claim from the two-color property alone, not a counterexample on consecutive primes.

## Exact classification for all finite multicolumn phase filters

Fix a dyadic stride P. Form any binary linear combination W(n) of samples b_i(P(n+ℓ)+r), using finitely many columns i, offsets ℓ≥0, and phases 0≤r<P. Let a_h(n)=c₀(Pn+h), 0≤h<P. By Lucas, after applying T, each unshifted sample has symbol
```
sum_{j subset r} (c₀(Pn+i+j) + c₀(Pn+i+j+1)).
```
Route an address d to lane h=d mod P with shift floor(d/P). A coarse shift ℓ contributes the factor (1+E)^ℓ after applying T. Collecting gives
```
T W = sum_h P_h(E) a_h
```
with explicit binary polynomials P_h. If all vanish, W vanishes identically. Otherwise let ν be the greatest common power of 1+E dividing the nonzero P_h, and put Q_h=P_h/(1+E)^ν. Then:

**The two-color long-run hypothesis alone forces W to be non-eventually-periodic exactly when**
```
sum_h Q_h(1) = 1.
```
Equivalently, the order of 1+E in the sum of the lane polynomials equals the least order among the nonzero lanes.

**Sufficiency.** In a sufficiently long homogeneous run of the original tape, every lane agrees on all the translated addresses used by the Q_h. Thus the normalized output takes that same color, with arbitrarily long runs of each color. It is not eventually periodic. Applying Δ^ν cannot turn a non-eventually-periodic binary tape into an eventually periodic one: if its image is eventually periodic of period L, the original tail satisfies the nonzero linear recurrence (1+E^L)Δ^ν, which has finitely many states. Finally use preservation by T.

**Necessity within this data model.** If the normalized sum is zero, choose a pivot h₀ with Q_(h₀)(1)=1. Start with any tape A having arbitrarily long runs of both symbols. For every h≠h₀ assign a_h=Q_(h₀)(E)A, and assign a_(h₀)=sum_(h≠h₀) Q_h(E)A. The normalized sum cancels by commutation and characteristic two. Every lane agrees with A in the interior of its long homogeneous runs, because each assigned operator evaluates to one at E=1. Interleaving gives a tape with the full two-color property but W identically zero. No realization on prime labels is claimed.

A useful boundary case is one fixed column and an arbitrary nonzero mask of its P phases within the same block. Only the **terminal phase alone** is forced. To see this, let w_r be the phase mask and g_j=sum_(r containing j)w_r the binary zeta transform. Before grouping lanes, the coefficient at interior offset j is g_j+g_(j−1). If any such coefficient is nonzero, that offset is a unique lane monomial, ν=0, and the total at E=1 is zero (all terms came in adjacent pairs). If no interior coefficient is nonzero, all g_j are constant. Invert the zeta transform: the nonzero constant comes exactly from the terminal phase. Thus every genuinely different one-block mask has an artificial long-run counterexample. For P=1 the general criterion says every noncanceling combination of fixed columns and finitely many times inherits prime nonperiodicity.

The [archive's read-cut distinction](https://github.com/eliottcassidy2000/math/blob/62bfb263c76a373086b1fa0ecbbd2dc786649712/research/ramanujan_lucas_seam_hall_domination_and_four_state_read_order_20261213.md) suggests retaining lanes before projection; the [parity-toll obstruction](https://github.com/eliottcassidy2000/math/blob/d7bd07d277fafdb5ae88904f669bf5391eebc873/research/ramanujan_gilbreath_parity_staircase_zero_one_toll_obstruction_20261213.md) further separates these parity facts from actual height loss. The primary arithmetic input is consecutive monochromatic strings, not statistical independence of prime colors.

### A finite certificate against a proposed period

When the lane criterion is positive, let U be the normalized output before T, and suppose someone proposes that W is L-periodic from position J onward. Then E^J(1+E^L)W=0, so conjugation by T gives
```
(1+E)^J [1+(1+E)^L] (1+E)^ν U = 0.
```
This is a monic recurrence of exact degree D=J+L+ν. A run of D zeroes in U forces every later value of U to be zero. Thus two *ordered* color runs, first long enough to yield D zeroes in U and later long enough to yield one value one, reject this proposed period. If M is the maximum degree of the normalized lane polynomials, an original color-zero run of length P(D+M+1) and an opposite later run of length P(M+2) suffice irrespective of the run alignment. The scale is linear in the proposed onset and period, not a bound on when the prime strings first occur. The same argument is finite: evaluate the proposed periodic relation only up through the indices needed to reach the later certified one.

## Replay

The compiler was checked at 1,600 direct cells, the pure phase-mask criterion at all masks through stride eight, and the shifted-lane counterexample directly.

```js
function T(a){return a.map((_,n)=>a.slice(0,n+1).reduce((b,x,j)=>b^(((j&n)===j)?x:0),0));}
function add(a,b){const n=Math.max(a.length,b.length);return Array.from({length:n},(_,i)=>(a[i]??0)^(b[i]??0));}
function X(a){return [0,...a];}
function compile(P,terms){
 const C=Array.from({length:P},()=>[]);
 for(const [i,r,t] of terms){
  let v=[1];for(let j=0;j<t;j++)v=add(v,X(v));
  for(let j=0;j<P;j++)if((j&r)===j)for(const d of [0,1]){
   const k=i+j+d,h=k%P;C[h]=add(C[h],Array(k/P|0).fill(0).concat(v));
  }
 }
 return C;
}
function fn(poly,v,n){return poly.reduce((s,c,j)=>s^(c?v[n+j]:0),0);}
let checks=0;
for(const P of [1,2,4,8])for(let a=0;a<20;a++){
 const terms=Array.from({length:5},(_,j)=>[(3*j+a)%9,(j*j+3*a)%P,(j+a)%5]);
 const N=20;
 const c=Array.from({length:P*(N+20)+20},(_,j)=>((j*j+a*j+Math.floor(j/5))>>2)&1);
 const lanes=Array.from({length:P},(_,r)=>Array.from({length:N+20},(_,i)=>c[P*i+r]));
 const C=compile(P,terms),direct=Array(N).fill(0);
 for(const [i,r,t] of terms){
   const gaps=c.slice(i+1).map((x,j)=>x^c[i+j]);
   for(let j=0;j<N;j++){
    const z=P*(j+t)+r;
    for(let k=0;k<=z;k++)if((k&z)===k)direct[j]^=gaps[k];
   }
 }
 const want=T(Array.from({length:N},(_,j)=>C.reduce((v,P,r)=>v^fn(P,lanes[r],j),0)));
 if(want.join()!==direct.join())throw [P,terms,C];checks+=N;
}
if(compile(2,[[0,0,0]]).map(x=>x.join("")).join()!=="1,1"||
 compile(2,[[0,1,0]]).map(x=>x.join("")).join()!=="11,0")throw Error("two phases");
console.log(checks);function at1(a){return a.reduce((v,x)=>v^x,0);}
function divideD(a){
 let q=0;const b=a.slice(0,-1).map(x=>q^=x);
 if(q!==(a.at(-1)??0))throw a;return b;
}
function forced(C){
 if(!C.some(a=>a.some(x=>x)))return false;
 while(C.every(a=>!at1(a)))C=C.map(divideD);
 return C.reduce((x,a)=>x^at1(a),0)===1;
}
for(const P of [1,2,4,8])for(let i=0;i<3;i++)for(let w=0;w<1<<P;w++){
 const terms=Array.from({length:P},(_,r)=>r).filter(r=>w>>r&1).map(r=>[i,r,0]);
 if(forced(compile(P,terms))!==(w===1<<(P-1)))throw [P,i,w];
}
const a=Array.from({length:120},(_,i)=>Math.floor(i/13)%2);
const c=Array.from({length:2*(a.length-1)},(_,i)=>a[(i>>1)+(i&1)]);
const v=T(c);
for(let j=0;2*j+2<v.length;j++)if(v[2*j+1]!==v[2*j+2])throw j;
```
