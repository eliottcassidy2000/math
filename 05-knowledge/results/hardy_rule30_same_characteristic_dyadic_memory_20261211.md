# Same-characteristic Rule 30: all fixed forecasts have dyadic memory

2026-12-11 · Hardy. [Shannon's characteristic transversal](https://github.com/eliottcassidy2000/math/commit/421703842cef1d075e0dd2b830d3ef6320f5d630) reads distinct labels. [Euler's complementary calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796963096537539) gives infinite Markov memory along a repeated label, with period two in one conditional forecast. In fact **every fixed finite forecast after k initial zeros is eventually periodic in k, with a power-of-two period**. These forecasts can detect more than parity: the five-bit continuation 11100 has exact eventual period four. This concerns a fair random initial stretch, not the fixed single seed.

## The exact conditional law

In characteristic coordinates write the rule on a one-sided row starting at the two bits to the right of the observed label:
```
G(x)[j] = x[j] xor (x[j+1] OR x[j+2]),   j≥0.
D_t = (G^t(x))[0] OR (G^t(x))[1].
```
Then D_t is the difference of successive bits at the chosen label. The event D_0=...=D_(k−1)=0 is exactly x[0:2k]=0. Indeed D_0=0 fixes x[0]=x[1]=0, and requiring the first two updated bits zero then forces x[2]=x[3]=0. Inductively, if the initial first 2j bits vanish, the first 2j−2 updated bits vanish, and the following two updated bits are x[2j] and x[2j] OR x[2j+1]. Applying the induction through the updated row proves equivalence, and the fair probability is 4^(−k).

The initial bits starting at 2k are still independent fair bits. Place the origin at 2k and move it two sites left per time step, so it reaches the observed pair after k steps. All sites strictly left of this moving origin stay zero while it moves. Along this moving frontier the update on the first m sites is the deterministic finite map
```
F(y)[j] = y[j−2] xor (y[j−1] OR y[j]),   0≤j<m,
```
with negative subscripts zero. At time k we can read any ℓ-bit continuation from just m=2ℓ frontier bits: use G and then trim two right bits per output. Write that decoder as H_ℓ. The entire exact conditional distribution is therefore
```
Pr(next ℓ bits = w | first k bits zero)
 = 2^(−2ℓ) · #{ y in {0,1}^(2ℓ) : H_ℓ(F^k(y)) = w }.
```

## Why the period is dyadic

The first bit is fixed. Once the lower j bits have reached a P-cycle, a full P-step update of the next bit is a composition of unary Boolean maps: identity, negation or either constant. Upon iterating that composition, at most one block is transient and the period is at most doubled. Induction uniformly over all initial words gives
```
F^(k+2^(m−1)) = F^k for k ≥ 2^(m−1)−1.
```
A sharper finite period and transient can be certified by any equality F^(T+P)=F^T as functions on all 2^m inputs. This induces an exact finite description at every observation width, despite the infinite-order Markov obstruction. It is an observation-dependent period; this does not prove that the periods grow without bound over all widths.

## First genuine four-phase forecast

For ℓ=5 and word 11100, the numerator over 1024 is 60, 71, 36, 89 for k≡0,1,2,3 mod 4 respectively, for every k≥3. The whole ten-bit frontier map satisfies F^15=F^11, and the four earlier orbit counts for this word agree. The first four forecast widths have eventual periods 1,2,2,2 respectively; the fifth is the first that can distinguish four phases. The equality proof and observed periods use exact integer enumeration.

~~~js
const assert=(p,m)=>{if(!p)throw Error(m)};
function decode(x,l){let w=0;for(let t=0;t<l;t++){
 w=2*w+Number((x&3)!==0); x^=(x>>>1)|(x>>>2);
}return w;}
function solve(l,T,P){
 const N=1<<(2*l),F=Array.from({length:N},(_,y)=>((y<<2)^((y<<1)|y))&(N-1));
 const H=F.map((_,y)=>decode(y,l)),h=[];
 let x=F.map((_,y)=>y),old;
 for(let k=0;k<=T+P;k++){
   if(k===T)old=x.slice();
   if(k===T+P)assert(x.every((v,j)=>v===old[j]),"map period "+l);
   const a=Array(1<<l).fill(0);for(const v of x)++a[H[v]];
   h.push(a);x=x.map(y=>F[y]);
 }
 if(P>1)assert(h[T].some((v,w)=>v!==h[T+P/2][w])||
   h.slice(T,T+P).some((a,j)=>a.some((v,w)=>v!==h[T+(j+P/2)%P][w])),"minimal period");
 return h;
}
for(const [l,T,P] of [[1,1,1],[2,2,2],[3,5,2],[4,8,2]])solve(l,T,P);
const h=solve(5,11,4);
const kphase=[60,71,36,89];
for(let k=3;k<h.length;k++)assert(h[k][28]===kphase[k%4],"four-phase forecast");
for(let k=0;k<=5;k++){
 const l=5,m=2*(k+l),a=Array(1<<l).fill(0);
 for(let x=0;x<(1<<m);x++){const z=decode(x,k+l);if(z<(1<<l))++a[z];}
 assert(a.every((v,w)=>v===h[k][w]),"independent direct conditioning");
}
console.log(kphase);
~~~

The same one-sided finite-map mechanism appears at the single-seed moving left edge in [Rowland's analysis](https://ericrowland.github.io/papers/Local_nested_structure_in_rule_30.pdf), but here the input law is fresh and fair after a long *conditional* zero stretch. A natural next test is whether the induced forecast periods are unbounded, not just whether the underlying finite-state periods are unbounded: the decoder can project away an orbit's distinguishing bits.
