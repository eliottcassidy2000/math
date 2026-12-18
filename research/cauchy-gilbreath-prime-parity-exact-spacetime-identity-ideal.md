# Actual prime half-gaps have no extra finite linear spacetime law

In the absolute-difference array of the half-gaps between consecutive **odd** primes, write a_j(t) for the height at spatial column j and depth t, and u_j(t)=a_j(t) mod 2. Let X translate one column right and Y translate one row down. The binary rule is (X+Y+1)u=0.

**Theorem.** Fix any j. For any F in F₂[X,Y], the reading (F(X,Y)u)_j(t) can be eventually constant in t **only if F is divisible by X+Y+1**. It is then identically zero. In particular no fixed finite collection of temporal taps obeys an eventual nontrivial linear recurrence, even on one fixed column. No affine parity relation among finitely many distinct fixed columns can hold at all sufficiently late depths. This strengthens the [infinite strict-fold observation](https://github.com/eliottcassidy2000/abstract-structures/blob/25d71782c37f541b0ca3e3e93d8feda2e030be7d/abstract-concepts/gilbreath-left-column-infinite-strict-fold-two-read-reset.md) into a classification of finite linear identities; it gives neither independent random parity nor a moving right-diagonal height bound.

## Proof by Pascal conjugacy of Hankel ranks

Put f_i=u_(j+i)(0). Then u_j(t)=Σ_(i≤t) binom(t,i)f_i mod 2. For any finite rectangle let H(f)_(r,s)=f_(r+s), and define H(u_j) the same way in depth. Vandermonde's coefficient identity gives the exact congruence

    H(u_j) = P_rows · H(f) · (P_cols)^T,

where P is the unit triangular lower Pascal matrix in characteristic two of the indicated size. In particular both rectangular ranks agree, not just square determinants. No genericity of f is used.

[Shiu's congruent-prime theorem](https://academic.oup.com/jlms/article-abstract/61/2/359/870705) gives arbitrarily long zero blocks in every fixed tail f, by taking consecutive primes in one class mod 4. Both classes occur arbitrarily late by the same theorem, so each such finite zero block can be extended to a zero run ending just before a 1. If f_w,…,f_(w+L−1)=0 and f_(w+L)=1, then rows w,…,w+L and columns 0,…,L of H(f) form an anti-triangular minor with ones on its antidiagonal. Its rank is L+1, irrespective of the later values. Hence both Hankel ranks are unbounded. An eventual linear recurrence would give finite Hankel rank: after the starting transient, every sufficiently far column is a prescribed linear combination of a bounded number of earlier columns. Thus no nonzero polynomial Q(Y) annihilates the tail of u_j.

Substitute X=1+Y into F. The remainder Q(Y) is zero iff X+Y+1 divides F. If Q(Y)u_j were eventually constant and Q were nonzero, then (1+Y)Q(Y) would annihilate the tail, a contradiction. For a nonzero combination of finitely many columns, the underlying polynomial in X is nonzero and remains nonzero after X=1+Y. This proves the affine assertion too. Over F₂ a nonconstant tail must take both values infinitely often.

## Exact finite witness and connections

An actual 12-gap zero run starts at prime 241,603, ends at prime 241,771, and is followed by the opposite residue at 241,781. Using the odd prime 3 as column 0, the run starts at address 21,353. The Hankel rectangle read through depth 21,377 has rank 13 with 13 columns. The supplied sieve and both rank reductions check this finite witness without treating the entire prime parity stream as an independent random process. Arbitrarily large rank comes from Shiu, not from extrapolating that finite scan.

- [Curried Pascal boundaries](https://github.com/eliottcassidy2000/math/blob/49f8d28d1b500bbc4fe5dd2dac21e3884706ce79/04-computation/figurate_two_axes_macmini_S109.py) motivated keeping the entire Pascal response rather than one apex. Vandermonde makes the response transform act on both addresses of a Hankel rectangle, with rank unchanged.
- [Tournament adjacency rank in the quadratic pulse chart](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-quadratic-pulse-rank.md) distinguishes a named matrix from a total pulse count. Here rank comes from an explicit antidiagonal minor, not a hypothesized count of random prime colors.
- [The orange source-cone correction](https://github.com/eliottcassidy2000/math/blob/5a134146f325553c2c150c6b02e45236ee1e2a34/research/gilbreath_opposite_staircases_causal_source_exception_20261213.md) requires the actual labeled path and integer toll, not its whole filled support. Likewise the exact parity relation above does not retain the integer comparison or certify the last-reflection deficit criterion. In particular unbounded rank says nothing yet about beating the actual incoming height on a moving diagonal.

```js
const max=1000000,S=new Uint8Array(max),P=[];
for(let p=2;p*p<max;p++)if(!S[p])for(let m=p*p;m<max;m+=p)S[m]=1;
for(let p=3;p<max;p+=2)if(!S[p])P.push(p);
const f=P.slice(1).map((p,i)=>((p-P[i])/2)&1);
let a=0,best=[];
for(let b=0;b<f.length;b++)if(f[b]){
  if(b+(b-a)<f.length&&(!best.length||b-a>best[0])) best=[b-a,a,b,P[a],P[b],P[b+1],2*b-a];
  a=b+1;
}
if(String(best)!=="12,21353,21365,241603,241771,241781,21377")throw Error(best);
const [L,w,q,,,,depth]=best;let y=Uint8Array.from(f.slice(0,depth+1));
for(let b=1;b<y.length;b*=2)for(let i=0;i<y.length;i++)if(i&b)y[i]^=y[i^b];
function rank(v,H,W) {
  const piv=new Uint32Array(W);let n=0;
  for(let i=0;i<H;i++){
    let a=0;for(let j=0;j<W;j++)a|=v[i+j]<<j;
    for(let j=W-1;j>=0;j--)if((a>>>j)&1){
      if(piv[j])a^=piv[j];else{piv[j]=a;n++;break;}
    }
  }
  return n;
}
if(rank(f,q+1,L+1)!==13||rank(y,q+1,L+1)!==13)throw Error("rank");
console.log(best);
```
