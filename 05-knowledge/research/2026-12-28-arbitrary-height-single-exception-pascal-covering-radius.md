# Arbitrary-height one-exception forced difference deadline = a repeated Pascal-code covering radius

2026-12-28. In the width-F simultaneous absolute-difference strip, boundary forcing is binary, each updated site is the absolute difference of itself and its old right neighbor, and only the leftmost initial site may exceed 1 (maximum H≥2). This is a separate bank from the [height-three all-k window theorem and partial-prefix bounds](https://github.com/eliottcassidy2000/math/commit/574b442283108bb9c3447e8df1e967edf0c50697). We give an exact polynomial-time deadline for every F,H, not a prime Gilbreath claim.

## Theorem

For F=1 the universal deadline is H−1. For F≥2 put s=F−1 and q=2^ceil(log2 s) (q=1 at s=1). Define R_s(m) for a vector of q nonnegative integer multiplicities by this recursion:

* At s=1, R_1(m)=floor(m_0/2).
* Otherwise set d=s−q/2>0, p=2^ceil(log2 d). Form a vector m' of length p by
  m'_j = #{i: 0≤i<q/2, i≡j mod p, m_i and m_(i+q/2) both odd}.
  Then R_s(m)=Σ_i floor(m_i/2)+R_d(m').

The minimum universal forcing length is exactly the least L with
\[
R_s(m(L))\ge H-1,\quad
m_i(L)=\lfloor L/q\rfloor+[i<L\bmod q].
\]
The recursion costs O(q) arithmetic operations across all levels and is constructive: an optimal boundary word can be recovered from a maximizing coset. In evaluating just the length one can use periodicity and binary search.

## Reduction to a code

The binary suffix stays binary. If its left neighbor trace is y=(y_0,...,y_(L−1)), a leftmost value initially H drops by one on each 1 until binary, and zeros do nothing. Every initial value becomes binary iff the trace has at least H−1 ones. For a fixed forcing word the trace is a coset of the homogeneous binary difference code:
\[
C_s(L)=\{(\sum_{j<s} x_j\binom tj\bmod2)_{t=0}^{L-1}: x\in\mathbb F_2^s\}.
\]
Indeed Δ^s y=b over F₂ on the first L−s positions. The first s bits are free by triangular reconstruction of the initial suffix. Conversely any center trace determines those forcing bits; the last s forcing bits do not affect the observed trace. For L<s all trace bits are free and the radius is zero.

Thus the maximum guaranteed number of hits over force words equals the covering radius max_y min_{c∈C_s(L)} wt(y+c). This is an exact physical requirement, rather than a mean over traces. Lucas's theorem gives period q for the homogeneous labels, and splitting t into its high bit and its lower q/2 positions yields the code
\[
C_s(q)=\{(u,u+v):u\in\mathbb F_2^{q/2}, v\in C_d(q/2)\}.
\]
The entire first block u is free because the lower Pascal square is triangular and invertible. The second-block difference is the code with d=s−q/2 columns, whose period is p.

## Proof of the repeated-code radius recursion

Allow an arbitrary multiplicity m_i for each residue label. A target coset center assigns A_i ones among the m_i copies, so its signed imbalance is α_i=m_i−2A_i. For pair i and j=i+q/2, given v_i, minimizing over the free u_i yields pair distance
\[
\frac{m_i+m_j-|\alpha_i+(-1)^{v_i}\alpha_j|}{2}.
\]
Each pair may be optimized independently before minimizing over v.

For any target, replace each imbalance with one of smallest possible magnitude (0 for even m, 1 for odd m), preserving the old sign if nonzero. The distance above cannot decrease for either v_i: if both counts odd, adding with the same sign has old magnitude at least 2 and subtracting has old magnitude at least 0; if exactly one count is odd, both old magnitudes are odd and at least 1; if both even, both old magnitudes are at least zero. Thus balancing repeated copies is not just a heuristic: there is always a maximizing center with all copy counts balanced.

If at least one count is even, the balanced pair distance is constant floor(m_i/2)+floor(m_j/2), independent of v. If both counts are odd, it is that same base plus a single mismatch bit against a freely chosen desired value of v_i (the relative signs specify it). Project the latter pair positions onto the period-p residues of C_d. This leaves exactly the multiplicity vector m' in the theorem. Maximizing over the relative signs and minimizing over v is precisely R_d(m'). This proves equality and the recursive construction. At s=1 the sole homogeneous bit is free, giving floor(m_0/2).

## Explicit consequences

The least length is finite, nondecreasing in H, and
\[
D(F,H+q)=D(F,H)+2q.
\]
Indeed adding 2q to L adds two copies of every label: R_s increases by q, while all parity data stay the same. R_s is nondecreasing in L (adding a coordinate cannot reduce the radius), and R_s(2q)=q. The periodicity follows for all H≥2 by comparing the first successful lengths before and after the shift.

The lower bound D≥2(H−1) for F≥2 follows from opposite traces in a coset, since constant 1 belongs to the homogeneous code. Equality holds **iff q divides H−1**. To attain exactly half the length in every trace, all coordinate multiplicities must be even: the Fourier coefficients of target signs grouped by residue label must vanish. The q labels are distinct, since the cyclic unipotent shift of a cyclic s-dimensional evaluation vector has order q; alternatively if two residue labels agree, Lucas bits j=2^k<s determine each of the log2 q low bits of t. Thus all m_i(L) are even, which for consecutive t occurs exactly when 2q divides L. Balanced copies give the converse.

If s=q (a power of two), the q labels form a basis, R_s=Σ floor(m_i/2). Write H−1=qm+r, 0≤r<q. Then
\[
D=\begin{cases}2qm&r=0,\\2qm+q+r&r>0.\end{cases}
\]
In particular at F=5,H=6 the exact one-exception deadline is 13, not merely the two-height-three hit law. The full all-initial-state height-H problem is different: for example a direct width-three, height-four finite replay has shortest unrestricted word 1111111, while the one-exception deadline at that height is also 7; no general equality is inferred from such a coincidence.

For H=3 this general recurrence reproduces F+1 for odd F and F+2 for even F≥2. A general elementary upper bound is 2q ceil((H−1)/q), but the exact recursion often improves it.

## Reproduction

The following JavaScript implements the recurrence and checks all centers for 91 small code-length pairs (s≤7,L≤12), which agreed exactly. The symbolic proof is not dependent on these checks.

~~~js
function q2(s){let q=1;while(q<s)q*=2;return q}
function rec(s,m){
  let q=q2(s),b=m.reduce((a,v)=>a+Math.floor(v/2),0);
  if(s===1)return b;
  let d=s-q/2,p=q2(d),n=Array(p).fill(0);
  for(let i=0;i<q/2;i++)
    if((m[i]%2)&&(m[i+q/2]%2))n[i%p]++;
  return b+rec(d,n);
}
function radius(s,L){
  let q=q2(s);
  return rec(s,Array.from({length:q},(_,i)=>Math.floor(L/q)+(i<L%q?1:0)));
}
function deadline(F,H){
  if(F===1)return H-1;
  let s=F-1,q=q2(s),lo=0,hi=2*q*Math.ceil((H-1)/q);
  while(lo<hi){let mid=Math.floor((lo+hi)/2);
    if(radius(s,mid)>=H-1)hi=mid;else lo=mid+1;}
  return lo;
}
function wt(x){let c=0;while(x){x&=x-1;c++}return c}
let checked=0;
for(let s=1;s<=7;s++)for(let L=0;L<=12;L++){
  let code=[];
  for(let x=0;x<1<<s;x++){
    let y=0;
    for(let t=0;t<L;t++){
      let z=0;for(let j=0;j<s;j++)if((t&j)===j)z^=(x>>j)&1;
      y|=z<<t;
    }code.push(y);
  }
  let R=0;
  for(let y=0;y<1<<L;y++){
    let d=L;
    for(let c of code){d=Math.min(d,wt(c^y));if(d<=R)break;}
    R=Math.max(R,d);
  }
  if(R!==radius(s,L))throw [s,L,R,radius(s,L)];
  checked++;
}
console.log(checked); // 91
~~~

## Connections and boundary

The [joint Walsh arity covering-radius result](https://github.com/eliottcassidy2000/each-problem/commit/d6e43adb09e3ab076dd7d5fbae0ff8021fad10ca) recovers a full observable law; here the same code invariant is an exact physical hit budget, not an observer count. The [Pascal boundary layers](https://github.com/eliottcassidy2000/math/commit/e13c4223c944e5a7c8c9e542522393d0ea2d20d9) supply the affine trace code, and [sparse boundary replay](https://github.com/eliottcassidy2000/math/blob/6cb892f2cb39cf37057a0d2aaa992a4e45574c3f/00-navigation/SESSION-LOG.md#L66610-L66615) motivates grouping by the literal labels rather than discarding physical positions. The crucial new fact is the pointwise two-copy balancing inequality: it makes weighted repeated-coordinate radii reduce recursively, rather than assuming a mean or an independent collection of trace constraints.

The forcing word is under experimental control in this model. No result here asserts that prime gaps supply it, or treats multiple initially nonbinary positions at arbitrary heights.
