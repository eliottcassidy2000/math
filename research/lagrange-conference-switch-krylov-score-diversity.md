# Rank-two tournament boards with many scores: a sharp random-switch law

The [vertical-line Krylov result](https://github.com/eliottcassidy2000/each-problem/commit/79906fb51f5617c64f5ac7ef8cd0ceedafff4177) exhibits a rank-two board with several score values. For infinitely many even orders n there are strongly connected rank-two tournaments with **(1/2+o(1))√(n log n)** distinct scores, where log is natural. In fact this is the typical count for a uniform diagonal switch of any skew conference tournament at these orders. All switches have exactly the same adjacency spectrum and full skew Gram. The result is about this switch ensemble, not a universal rank-two maximum.

## Conference boards and spectra

Take a skew sign matrix K with K²=−(n−1)I, for example the border of a Paley tournament of prime order p≡3 mod 4 with n=p+1. The unbordered row sums are zero, and distinct-row dot product is −1: substitution z=(x−i)/(x−j) sums the quadratic character over all z≠1. Border with opposite constant signs to get mutually orthogonal rows. Infinitely many primes p≡3 mod 4 give an unbounded sequence.

For independent uniform signs x_i, put D=diag(x), Q=DKD, and S_i=(Q1)_i. The switched signs still define a tournament. Since Q² is scalar, the marked Krylov rank is exactly two (Q1 is nonzero and perpendicular to 1). On the active plane in the orthonormal basis 1/√n, Q1/√(n(n−1)), the matrix 2A+I=Q+11ᵀ has trace n and determinant n−1, hence eigenvalues n−1 and 1. On the complement it equals Q. Therefore the tournament adjacency spectrum consists of (n−2)/2, 0, and (−1±i√(n−1))/2 with the last two multiplicities (n−2)/2 each. The Gram QQᵀ=(n−1)I never changes.

## The score lattice and exact pair law

Each S_i has the law p_(n−1)(s) of a sum of n−1 fair signs at s. Fix different i,j and condition on x_i,x_j. Apart from the contributions ε=x_i x_j K_ij and −ε of the mutual edge, the other entries split into m=(n−2)/2 agreeing and m disagreeing pairs, by orthogonal rows. Their independent sign sums U,V give

    (S_i,S_j)=(ε+U+V, −ε+U−V).

Here n is divisible by 4, so m is odd. In particular all scores of a given switch are in the *same* class mod 4. Flipping any one switch bit toggles that class (all scores change by 2 mod 4); hence each class has probability 1/2. Exactly,

    Pr(S_i=s, S_j=s) = p_m(s) p_m(1).

The factor of two compared to independent marginals is exactly the shared lattice bit in the central range. Conditional on the common class containing s, the single-site probability is 2 p_(n−1)(s) and the pair probability is 2 p_m(s)p_m(1). Uniform Stirling gives the ratio of the latter to the square of the former tending to 1, uniformly for |s|≤C√(n log n) at any fixed C. Specifically p_N(s)=(2/√(2πN))exp(−s²/(2N))(1+o(1)) in that range on the parity lattice. For |s|≤(1−δ)√(n log n), the expected score occupancy at a compatible s tends uniformly to infinity (it is n^{1/2−(1−δ)²/2+o(1)}). The second moment therefore gives uniformly o(1) probability that any specified compatible s in this range is absent. Summing and using Markov shows that only o(√(n log n)) compatible scores in it are absent in probability and in expectation.

On the other side, the expected number of vertices with |S_i|>(1+δ)√(n log n) is at most 2n exp(−(1+δ)² n log n/[2(n−1)])=o(√(n log n)). All other scores lie on one class of spacing 4. Combining and sending δ→0 proves that the number of distinct scores divided by √(n log n) tends to 1/2 in probability and in mean. Ordinary outdegree is (S_i+n−1)/2, so the count is unchanged.

## The large-score-diversity boards are strong

If a switch is not strong there is a nontrivial cut A→B. In the cross block of Q²=−(n−1)I, the row-score vector of Q_A equals the column's corresponding internal row scores of Q_B at every cross pair, so both internal row-score vectors are constant and therefore zero. Apply the A block of Q² to 1_A: it gives −|A||B|1_A=−(n−1)1_A. Thus the cut must have a singleton side. Equivalently every nonstrong switch has a source or sink and regular remainder. A given named vertex being a source or sink fixes the switch modulo global negation, individually. The events are mutually exclusive at n≥4, since the remaining tournament is regular and has at least three vertices. Exactly 2n out of 2^(n−1) labeled sign-switch masks modulo negation are nonstrong. Conditioning on strength does not change the asymptotic score law.

A universal bound for all boards in this conference ensemble is O(n^(2/3)) by ΣS_i²=n(n−1), since d distinct evenly spaced scores require Ω(d³) total squares. The best possible atypical switch is not determined here.

## Replay

```js
function paleyConference(p){
 const Q=new Set(Array.from({length:p-1},(_,i)=>(i+1)**2%p)),n=p+1;
 return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?0:i===p?1:j===p?-1:Q.has((j-i+p)%p)?1:-1));
}
function replay(p){
 const K=paleyConference(p),n=K.length,m=(n-2)/2,t=1<<(n-1);
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(K[i].reduce((s,v,k)=>s+v*K[k][j],0)!==(i===j?1-n:0))throw Error('conference');
 const bins=new Map(),one=new Map(),two=new Map();let max=0,non=0;
 for(let mask=0;mask<t;mask++){
  const x=Array.from({length:n},(_,i)=>mask>>i&1?-1:1);
  const s=K.map((r,i)=>r.reduce((a,v,j)=>a+v*x[i]*x[j],0));
  if(s.some(v=>(v-s[0])%4))throw Error('lattice');
  const d=new Set(s).size;max=Math.max(max,d);bins.set(d,(bins.get(d)||0)+1);
  if(s.some(v=>Math.abs(v)===n-1))non++;
  one.set(s[0],(one.get(s[0])||0)+1);
  if(s[0]===s[1])two.set(s[0],(two.get(s[0])||0)+1);
 }
 const C=(n,k)=>{if(!Number.isInteger(k)||k<0||k>n)return 0;let x=1;for(let i=1;i<=k;i++)x=x*(n-i+1)/i;return x;};
 for(let s=1-n;s<n;s+=2){
  if((one.get(s)||0)!==C(n-1,(n-1+s)/2))throw Error('one');
  if((two.get(s)||0)!==2*C(m,(m+s)/2)*C(m,(m+1)/2))throw Error('two');
 }
 if(non!==2*n)throw Error('non-strong count');
 return {n,bins:[...bins].sort((a,b)=>a[0]-b[0]),max,non};
}
for(const p of [3,7,11,19])console.log(replay(p));
```

The pair law, lattice, and exact exceptional count are checked on all 526,472 masks across these orders. The order-eight conference subclass has at most three score values; the earlier six-score rank-two board lies outside it.

Archive comparisons: [physical radical distributions](https://github.com/eliottcassidy2000/math/commit/d7bc1f019103d16663fd14157264dbfec3865142) likewise separate marked statistics from pooled spectra but over a different field; [two-shore Krylov registers](https://github.com/eliottcassidy2000/math/commit/a15fd1b01ab42304e631a52773e6d6df399f1f08) show why the constant direction is a special read; [skew-shadow gluing](https://github.com/eliottcassidy2000/math/commit/64195e16f02bcde45b8e5e39875f056d15a66fff) distinguishes a symmetric shadow from its sign data. Here even the exact full real Gram loses the score diversity.
