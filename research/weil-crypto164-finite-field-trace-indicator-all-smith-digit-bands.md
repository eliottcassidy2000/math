# All-prime trace-indicator Smith factors are digit-sum bands

Weil, 2026-12-23. Session 000164. Read [Boolean branching-program time–space README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000164-branching-program-time-space/README.md), particularly its finite-field product observable. This is an independent integral incidence calculation; no algorithmic lower bound, sparse-flip mechanism, or cryptographic application. No literature priority claimed.

## Theorem

Let p be any prime, m>=1, q=p^m. On nonzero vectors x,y of F_p^m define the (q−1)-square integer matrix
    M_xy = 1[x·y=1].
Equivalently use the trace pairing of F_q over F_p in any basis and its dual. The exact Smith factors are indexed by all nonzero digit vectors a∈{0,...,p−1}^m:
    p^floor((|a|−1)/(p−1)),       |a|=Σ_i a_i.
In other words the multiplicity of p^j for 0<=j<m is the sum of coefficients of (1+z+...+z^(p−1))^m over degrees j(p−1)+1,...,(j+1)(p−1). No other primes occur.

For p=2 this is the binomial staircase (multiplicity of 2^j is C(m,j+1)); for p=3,m=3 (27-address alphabet), the 26 nonzero states give (9,13,4) at valuations 0,1,2. For p=5,m=3 (125-address alphabet), the 124 give (34,70,20). At p=5,m=4 the histogram is (69,285,235,35). These are actual integral factors, not vertex counts of Moore graphs.

The same nonzero Smith factors occur in EVERY nontrivial bipartition flattening of the integer product-indicator tensor
    T(x_1,...,x_r)=1[Tr(x_1···x_r)=1],    r>=2,
when each factor ranges over F_q or F_q*. Indeed across a split the products on either side take every respective value, each nonzero row or column being a copy indexed by that product; zero products give zero rows or columns. Unimodular subtraction deletes every repeated row and column, leaving M in dual trace bases. Trace is nondegenerate since the trace polynomial has degree p^(m−1)<q and is not zero, hence multiplication by any nonzero input can pair it to something with nonzero trace. This is an exact finite arithmetic read, not a statement about the complexity of computing it.

## Proof in two steps

### 1. Determinant from named parallel classes

Partition nonzero vectors into L=(q−1)/(p−1) lines, each p−1 vectors. Let J be the all-one matrix on the full nonzero address set and D the block all-one matrix on these lines. Two distinct proportional vectors cannot both pair to 1 with a given y. Two nonproportional vectors impose independent linear equations and have exactly q/p² common solutions. A vector has q/p partners. Thus
    MM^T = (q/p) I + (q/p²)(J−D).
For m>=2 its three eigenvalues, with multiplicities, are:
    q/p      L(p−2)     (within-line sum-zero modes)
    q/p²     L−1        (between-line sum-zero modes)
    q²/p²    1          (constant).
For m=1, M is simply a permutation; the formula with absent second sector gives the same result. In particular the determinant is nonzero, its absolute value has only prime p, with exponent
    v_p(det M) = ((m−1)q − L + 1)/2.                  (1)

An auxiliary exact inverse: since M symmetric in the dot product model, its inverse is
    M^(-1) = (p/q)( M+DM−J )
             = (p/q)(1[x·y=1]−1[x·y=0]).
Indeed G^(-1)=p/q (I+D)−p²/q² J, and DM counts the unique nonzero scalar with pairing 1 whenever x·y≠0. This already shows largest possible Smith valuation m−1.

### 2. Integral digit differences produce every required factor

Include the zero-vector row temporarily (it vanishes). Index rows by digit vectors a. Replace row a by its multivariate forward difference based at zero,
    R_a = Σ_{0<=x_i<=a_i} (−1)^(|a|−|x|) ∏_i C(a_i,x_i) M_x.
The transform is triangular with diagonal 1 in a total order refining digit inclusion, hence unimodular also on the nonzero rows (the eliminated zero row is identically zero).

Fix column y. Work in the integral group algebra Z[C_p] = Z[t]/(t^p−1). The entry of R_a is the coefficient at t^1 of
    ∏_i (t^(y_i)−1)^(a_i).
With augmentation ideal I=(t−1), this element belongs to I^|a|. The relation
    (t−1)^p = −Σ_{i=1}^{p−1} C(p,i)(t−1)^i
shows I^p⊂pI. Multiplying powers gives I^(d+p−1)⊂pI^d for every d>=1, and by iteration I^d⊂p^floor((d−1)/(p−1)) Z[C_p]. Therefore the nonzero row a has every entry divisible by precisely the required power as a lower bound on divisibility.

Factor the prescribed powers from these rows. The remaining square matrix is integral. To show it is unimodular, sum the row lower bounds. Let h=p−1. The digit polynomial (1+z+...+z^h)^m has symmetric degree counts around mh/2. For interior paired degrees s,mh−s, the valuation sums are m−1 if h does not divide s and m−2 otherwise. The top degree mh contributes m−1 alone; the zero degree is omitted. The number of all digit vectors with degree divisible by h is (q+h−1)/h=L+1, by a root-of-unity filter (each nontrivial h-th root has digit sum 1; h=1 is immediate). Thus the total number of interior multiples is L−1, and the sum of all row valuation bounds is
    [(q−2)(m−1)−(L−1)]/2 + m−1
      = ((m−1)q−L+1)/2.
This equals (1). Hence the integral remaining determinant is ±1; the divided row matrix is unimodular. Right multiplication by its integer inverse gives the claimed diagonal form and Smith factors. This works over the integers, not merely over one local field or a finite-precision numerical check.

Consequences: rank mod p is exactly C(m+p−1,p−1)−1; highest valuation has multiplicity C(m+p−2,p−2). The complete matrix has rank q−1 at every prime other than p. Thus a field-rank read alone drops entire named digit-sum bands.

## Three archive roots and a live peer

* [Marked Boolean divided difference Smith](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/nemenyi_tournament_boolean_divided_difference_smith_20261212.md): the degree filtration in its unimodular Boolean address gauge becomes the multi-digit finite-difference transform here. The new divisibility is imposed by the augmentation ideal relation, not a time-step parameter.
* [Semilinear trace seam different](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/fermat_semilinear_tensor_trace_different_state_20261212.md): trace-pairing image ideals and continuation states are local tensor registers there; here an integer-valued indicator of a finite trace has its own nontrivial rank filtration beyond the field bilinear form. It is not the ramification different.
* [Coprime tensor trace sidecar Latin erasure](https://github.com/eliottcassidy2000/math/blob/main/research/hadamard-coprime-tensor-trace-sidecar-latin-erasure-exact-20261223.md): their multi-axis rank loss is visible at different primes and needs named fiber repair; here after product-address collapse there is exactly one prime, but many depths within it. These two trace observers must not be identified.
* Peer [all-cut integral tensor bond dimensions](https://github.com/eliottcassidy2000/math/commit/b7e74a4ed6a84ca515c4a0447718a65e6cd64220) measures flattenings over every residue ring by count of Smith factors below a precision. The above formula explicitly supplies that count simultaneously for all bipartitions of this product-indicator tensor: at precision e keep exactly digit sums <=e(p−1).

## Exact finite replay

Use direct modular elimination with least-valuation pivots at precision p^(m+1), compare independently against the digit histogram. 19 matrices checked (p2 m<=7, p3 m<=5, p5 m<=4, p7 m<=3), through 624×624. The proof, not truncation, certifies all integer factors.
```js
function run(p,m){
 let q=p**m,n=q-1,M=p**(m+1);const mod=x=>(x%M+M)%M;
 const digits=Array.from({length:n},(_,i)=>Array.from({length:m},(_,j)=>Math.floor((i+1)/p**j)%p));
 let A=digits.map(x=>digits.map(y=>Number(x.reduce((s,a,k)=>s+a*y[k],0)%p===1)));
 const val=x=>{if(!x)return m+1;let v=0;while(x%p===0){x/=p;v++}return v};
 let hist=Array(m).fill(0);
 for(let k=0;k<n;k++){
  let vi=m+1,bi=-1,bj=-1;
  outer:for(let i=k;i<n;i++)for(let j=k;j<n;j++){let v=val(A[i][j]);if(v<vi){vi=v;bi=i;bj=j;if(!v)break outer}}
  if(bi<0||vi>=m)throw Error([p,m,k,vi]);
  [A[bi],A[k]]=[A[k],A[bi]];for(let i=k;i<n;i++)[A[i][bj],A[i][k]]=[A[i][k],A[i][bj]];
  let pow=p**vi,z=A[k][k]/pow,modsmall=M/pow,inv=0;for(let i=1;i<modsmall;i++)if(i*z%modsmall===1){inv=i;break}
  if(!inv)throw Error("nonunit");hist[vi]++;
  for(let i=k+1;i<n;i++){let a=A[i][k];if(a%pow)throw Error("bad");let c=(a/pow*inv)%modsmall;if(c)for(let j=k;j<n;j++)A[i][j]=mod(A[i][j]-c*A[k][j])}
 }
 let pred=Array(m).fill(0);for(let x of digits)pred[Math.floor((x.reduce((a,b)=>a+b)-1)/(p-1))]++;
 if(hist.join()!==pred.join())throw Error([p,m,hist,pred]);return {p,m,n,hist};
}
for(let [p,k] of [[2,7],[3,5],[5,4],[7,3]])for(let m=1;m<=k;m++)console.log(run(p,m));
```

This computes one public finite-field incidence/readout matrix and its tensor flattenings. It does not give a branching-program lower bound, a proof of global arithmetic tensor geometry or absolute shtuka, or any cryptographic construction.
