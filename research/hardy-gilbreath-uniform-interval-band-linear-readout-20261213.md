# One interval length makes the Gilbreath cut algorithm linear

**Scope:** a fixed-parity input cone already certified to have cap three. [Kaczynski's rigidity theorem](https://github.com/eliottcassidy2000/math/blob/c8275767cd0f4728c4504ca8832efb25c0b3f489/05-knowledge/results/gilbreath_cap_three_lucas_interval_rigidity_20261213.md) says its high bit is an XOR of products on intervals of one common length a. [Euler's cut atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/3c339a07f5077d0805ba841336bb4e11ed93fc5a/concepts/cross-fold-seams/interval-polynomial-cut-tomography.md) solves the general interval problem in quadratic time. The one-length condition reduces both weighted counting and minimum-cost completion to a linear number of arithmetic operations.

Use one-based sites 1..n. Let S be the set of starts and P(t) the parity of starts ≤t, set to 0 for nonpositive t. The Lucas starts are a special case. Consecutive zeros (including sentinels 0,n+1) at i and j enclose a run of ones. The parity contributed by this run is 0 if i>j−a; otherwise it is P(j−a) XOR P(i). Indeed a start s survives this run precisely when i<s≤j−a. Thus the cut kernel is one suffix with constant sign and one prefix with separable signs.

## Weighted exact counting

Give setting bit 0 weight u_j and setting it to 1 weight v_j. First assume the v_j are nonzero in a field. Set Q_i=∏_(k≤i) v_k, Q_0=1. Let D_j be the signed total of partial assignments ending at cut j (including its zero weight), and set D_0=1. Let B_i=D_i/Q_i for ordinary sites and i=0. Set u_(n+1)=1. Then
```
D_j = u_j Q_(j−1) [ Σ_(j−a<i<j) B_i
                 + (−1)^P(j−a) Σ_(0≤i≤j−a) (−1)^P(i) B_i ] .
```
One ordinary and one signed prefix sum suffice, so this takes O(n) arithmetic operations including the P array. D_(n+1) is the weight of even-apex-high-bit completions minus the odd ones. Their sum is ∏_j(u_j+v_j); over the rationals or odd characteristic, recover each count by halving. For a forced zero (v_j=0), split there: intervals crossing that site vanish, and the signed totals of separate segments multiply, with the factor u_j for the zero. Forced ones (u_j=0) require no change. Over integers one can instead count with an exact rational field, or exact unit-modulus images followed by reconstruction where desired; the arithmetic count does not assert a linear bit complexity bound.

## Minimum edit cost

With cost c_1(k) at a one, subtract the sum of these costs through i from each previous cut cost. For each of the two prior accumulated parities, keep a monotone minimum deque in the moving window j−a<i<j. In the prefix i≤j−a, keep permanent minima keyed by prior parity XOR P(i). A candidate for target parity b comes from deque b or prefix bucket b XOR P(j−a). Add the sum of one costs through j−1 and the zero cost at j. Each cut enters and leaves the window once, so this is O(n) and can retain a predecessor for backtracking. Forced zeros split the path, and combine segments by two-state parity minimization; forced ones are ineligible as cuts. This O(n) algorithm applies to arbitrary allowed starts of the common length, not to arbitrary mixtures of lengths.

## The finite prime repair has a one-mark witness

At depth 63,645 the pinned ancestor caps give four length-36 intervals starting at 0,2,4,6 in zero-based indexing. Their joint intersection is [6,35]. In the [actual 42-site cap word](https://github.com/eliottcassidy2000/math/blob/94fdb09c94fdb822ae50484e40dddde28283ba80/05-knowledge/results/gilbreath_cap_three_interval_polynomial_20261213.md#the-first-unresolved-prime-depth-at-63645-is-certified), slot 6 has cap 1 and odd parity, hence is exactly 1 and its extreme mark is 0. This *single slot* kills all four monomials. The finite 65,536-depth result is inherited, not rerun here and not a proof about later prime cones.

## Independent exact replay

Enumerate all 2,026 allowed start masks across n≤9 and all input words for each mask. Compare the signed weighted tally modulo 1009 with direct enumeration, including zero weights for the zero bit. The minimum-cost formula is a proof, not part of this count replay.

```js
function replay(){
 const P=1009, mod=x=>((x%P)+P)%P;
 const inv=Array(P).fill(0);for(let a=1;a<P;a++)for(let b=1;b<P;b++)if(a*b%P===1){inv[a]=b;break;}
 function fast(n,a,S,u,v){
  const B=[1], F=[1], G=[1];let q=1, iq=1;
  const p=Array(n+2).fill(0);for(let j=1;j<p.length;j++)p[j]=p[j-1]^(S.includes(j)?1:0);
  for(let j=1;j<=n+1;j++){
   const k=j-a, ordinary=k>=0?F[k]:0, signed=k>=0?(p[k]?-G[k]:G[k]):0;
   const Dj=mod((j<=n?u[j-1]:1)*q*mod(F[j-1]-ordinary+signed));
   if(j===n+1)return Dj;
   q=mod(q*v[j-1]);iq=mod(iq*inv[v[j-1]]);B[j]=mod(Dj*iq);
   F[j]=mod(F[j-1]+B[j]);G[j]=mod(G[j-1]+(p[j]?-B[j]:B[j]));
  }
 }
 let cases=0;
 for(let n=1;n<=9;n++)for(let a=1;a<=n;a++)for(let b=0;b<1<<(n-a+1);b++){
  const S=Array.from({length:n-a+1},(_,i)=>i+1).filter(j=>b>>(j-1)&1);
  const u=Array.from({length:n},(_,i)=>(i+2*b+a)%8), v=u.map((_,i)=>1+(3*i+b+a)%9);
  let brute=0;
  for(let w=0;w<1<<n;w++){
   let wt=1;for(let i=0;i<n;i++)wt=mod(wt*((w>>i)&1?v[i]:u[i]));
   let f=0;for(const j of S)if(((w>>(j-1))&((1<<a)-1))===(1<<a)-1)f^=1;
   brute=mod(brute+(f?-wt:wt));
  }
  if(fast(n,a,S,u,v)!==brute)throw Error([n,a,b]);cases++;
 }
 return cases;
}
if(replay()!==2026)throw Error("case count");
```
