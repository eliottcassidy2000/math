# The candidate cap is sufficient on the first square omission packet

[Hadamard's omitted-set obstruction](https://github.com/eliottcassidy2000/math/commit/bc6bb5ca0b282af58510508fb434f2bc5c25f469) forbids a universal cap above 1/(k+r−1) for fractional r-guards on k-rows. The sharp pair cases for triples and quadruples are in the [pair-guard proof](https://github.com/eliottcassidy2000/math/commit/c3f8ac31751ea259fcd25417781af55aa54c681e). Here is a uniform positive result for 1≤r<k on a packet with **k+r prime slots**, one more than the obstructing packet. This includes triple guards on four-prime rows with seven slots. It does not settle larger supports.

**Theorem.** If at most k+r weights are positive and the largest is at most their total mass divided by k+r−1, then nonnegative prices on k-rows saturate every r-guard marginal, so the exact fractional bill is e_r(w)/binom(k,r). Shorter guards can also be allowed when the original reciprocal mass is ≤1, by the usual extension-cost bound. Pad with zero weights if needed; a positive-price row cannot include a zero weight because it would contribute to a zero guard marginal.

**Square inverse.** Work on n=k+r slots, and index every row by its omitted r-set T. Write b_A for the desired guard marginal (ultimately b_A=∏_(i∈A)x_i). The row sum over omitted sets disjoint from any smaller S would necessarily be
```
B_S = Σ_(A⊇S, |A|=r) b_A / binom(k−|S|,r−|S|).
```
Each row containing S contributes to exactly that many r-guards containing S. Inclusion–exclusion now gives its unique candidate price Y_T=Σ_(S⊆T)(−1)^|S| B_S: the only omitted set of size r containing all of T is T itself. This is a left inverse of the incidence map, which is square since binom(n,k)=binom(n,r). Hence this candidate always gives the stated marginals, with signs still to be checked.

For a product input, the coefficient of b_A in Y_T depends only on j=|A∩T|. By the beta integral,
```
c_j = Σ_(l=0)^j (−1)^l binom(j,l) / binom(k−l,r−l)
    = (k−r) ∫_0^1 t^(r−j) (t−1)^j (1−t)^(k−r−1) dt
    = (−1)^j (k−r)(r−j)!(k−r+j−1)!/k!.
```

**Why the denominators are harmless at the candidate cap.** Rescale x so max_i x_i≤1 and Σ_i x_i=n−1. Put d_i=1−x_i; the deficits are nonnegative and sum to one. Partition them into d_T and d_U, where U is the complement of T. In the expansion of Y_T, the coefficient of a specified deficit monomial using u coordinates of T and v of U is
```
(−1)^v A_u,      A_u=(k−r)(r−u)!(k−r+u−1)!/k!,
```
when u+v≤r, and zero otherwise. Indeed the coefficient is
```
(−1)^(u+v) Σ_j c_j binom(r−u,j−u) binom(k−v,r−j−v).
```
After substituting c_j and writing j=u+h, the sum apart from a positive prefactor is the alternating binomial integral of t^(k−r+u−1)(1−t)^(r−u−v), giving exactly the displayed coefficient. In particular the magnitude depends on u but not v.

Therefore
```
Y_T = Σ_(u=0)^r A_u e_u(d_T) · Σ_(v=0)^(r−u) (−1)^v e_v(d_U).
```
Every bracket is nonnegative. Indeed e_0=1 and the elementary symmetric sums of d_U are decreasing: (v+1)e_(v+1)≤e_1 e_v≤e_v. Pair the even and next odd terms, with a possible nonnegative last even term. Thus every candidate row price is nonnegative. Rescaling back preserves saturation.

A sharp packet-size conclusion follows: packets of size k+r−1 are feasible at this cap only in the equal-weight case, and the prior omitted-set obstruction defeats any larger universal cap already at that size. At the next packet size k+r, the cap works for *every* allowed unequal weighting. No claim is made at size k+r+1 or on the unrestricted Turán/activation problems.

**Replay.** Invert the exact square marginal equations for 120 integer-deficit packets, checking 8,576 guard marginals and all price signs.
```js
function choose(n,r){if(r<0||r>n)return 0;let z=1;for(let i=1;i<=r;i++)z=z*(n-i+1)/i;return z}
function pc(x){let n=0;for(;x;x&=x-1)n++;return n;}
let checks=0,packets=0,seed=19;
function rng(m){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return(seed>>>10)%m;}
for(let k=2;k<=6;k++)for(let r=1;r<k;r++){
  const n=k+r, lim=1<<n, C=Array.from({length:r+1},(_,j)=>choose(k-j,r-j));
  const Q=C.reduce((a,b)=>a*b,1),R=[];
  for(let A=0;A<lim;A++)if(pc(A)===r)R.push(A);
  for(let trial=0;trial<8;trial++){
    const d=Array(n).fill(0),U=24;
    for(let j=0;j<U;j++)d[rng(n)]++;
    const w=d.map(x=>U-x),Pm=Array(lim).fill(1);
    for(let A=1;A<lim;A++){let b=A&-A;Pm[A]=Pm[A-b]*w[31-Math.clz32(b)];}
    const S=Array(lim).fill(0);
    for(const A of R){let B=A;for(;;){S[B]+=Pm[A]*Q/C[pc(B)];if(!B)break; B=(B-1)&A;}}
    const Y=R.map(T=>{let z=0,B=T;for(;;){z+=((-1)**pc(B))*S[B];if(!B)break;B=(B-1)&T;}if(z<0)throw Error("positivity");return z;});
    for(const A of R){let b=0;R.forEach((T,i)=>{if(!(A&T))b+=Y[i]});if(b!==Q*Pm[A])throw Error("marginal");checks++;}
    packets++;
  }
}
console.log({checks,packets});
```
