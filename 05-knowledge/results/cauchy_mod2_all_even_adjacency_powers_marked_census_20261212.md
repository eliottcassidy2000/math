# All even adjacency powers: the marked nilpotency census

The previous [fourth-power rank law](cauchy_mod2_square_zero_root_weighted_rank_law_20261212.md) and [Hadamard's fourth-power rate and inter-order transfer](https://github.com/eliottcassidy2000/math/commit/f48b75ecafcedb8816942eaeb8fb657ba06e4de3) extend to every fixed even exponent. This is an exact dictionary for labeled simple graphs, or for disagreement graphs of two labeled tournaments (one reference and one moving tournament). The absolute shtuka construction is not supplied here.

Let A be a simple adjacency matrix over F₂, c the all-ones vector, d=Ac, H=I+ccᵀ and S=AH. Write m=n−(n mod 2). For even n, S itself is symplectically alternating with form H; for odd n, use T, the compression of S to c⊥ in the splitting ⟨c⟩⊕c⊥. For a positive integer t,

| Parity | Equivalent to A^(2t)=0 |
|---|---|
| Even | S^(2t)=0 and S^t c=0 |
| Odd | T^(2t)=0 and T^(t−1)d=0 |

The mark carries the whole filtration: for j≥1, A^j c=0 is equivalent to S^j c=0 in even order and T^(j−1)d=0 in odd order. In particular for 1≤j≤t the exact count N_n(t,j) of A with A^(2t)=0 and A^j c=0 also counts the outputs with diag(A^(2j))=0 under the first condition.

## Why the rank-one change works in every degree

Every positive power satisfies cᵀ A^k c=0. For odd k, A^k is alternating, since its quadratic value is that of A on A^((k−1)/2)x. For even k the identity xᵀx=cᵀx over F₂ reduces the assertion to half the exponent. Therefore in expanding S^k=(A+d cᵀ)^k, every word with two or more rank-one factors vanishes. The exact remaining expression is

    S^k = A^k + Σ_{p+q=k, p≥1,q≥0} (A^p c)(cᵀ A^q).

If A^t c=0, all terms in the sum for k=2t vanish. On the other hand diag(A^(2t))=A^t c, so A^(2t)=0 forces this condition. Thus A^(2t)=0 if and only if S^(2t)=0 and A^t c=0.

In even order, multiplying the expression for S^k by c gives S^k c=A^k c (all pairings with k≥1 vanish, and cᵀc=0). The standard bijection A↔S follows from H²=I and H S=H A H alternating. In odd order, S has blocks [0,d*;0,T]; here * is the dot-product functional on c⊥. Also S^k d=A^(k+1)c because cᵀ A^k d=0 for k≥0. Its upper coordinate vanishes by alternation of T^h for all h≥0 under the symplectic form on c⊥; the lower coordinate is T^k d. Thus the fixed marked filtration is T^(j−1)d. Finally S^(2t) has lower-right block T^(2t) and upper-right block d* T^(2t−1), the latter vanishing once T^(t−1)d=0. Every symplectically alternating T and every d∈c⊥ give exactly one A, whose blocks are [0,d*;d,T].

## Exact orbit sums and adjacent-order transfer

Use all symplectically alternating nilpotent chain shapes of dimension m with lengths ≤2t. Each chain multiplicity is even. Let W be the symplectic orbit size from the previous paired-chain formula, b_i the number of chains of length at least i, and B_j=b₁+⋯+b_j, with B₀=0. Then each shape contributes

    even n: W (2^B_j−1)/(2^m−1)
    odd n:  W 2^B_(j−1).

In the even case this is transitivity on a fixed nonzero mark. In the odd case it is the free choice of d in the required kernel. Consequently, whenever 1≤j<t and m>0 is even,

    N_(m+1)(t,j+1) − N_(m+1)(t,1) = (2^m−1) N_m(t,j).

This recovers the fourth-power relation at (t,j)=(2,1). Example: at n=7, the numbers of A with A^4=0, A^6=0 and A^8=0 are 20,224, 80,704 and 262,144, respectively. The first two need not coincide even though both are below the maximum possible chain cutoff in order seven.

## Leading rates

For fixed t, write b_i=m/(2t)+x_i. As in the linked fourth-power proof, the orbit weight is within fixed factors of 2^((m²−Σ b_i²)/2), and subtracting the mean leaves a summable discrete Gaussian in the 2t deviations. For fixed j in 1..t the nonzero mark factors tilt that Gaussian by a bounded linear functional. A balanced even b-vector gives a lower bound of matching order. Dividing by 2^binom(n,2) and replacing m by n or n−1 yields

    Pr(A^(2t)=0 and A^j c=0)
       = Θ_t( 2^(−n²/(4t) − (t−j)n/(2t)) ).

In particular there is no linear term in the exponent when j=t. For even t, choosing j=t/2 shows that among A with A^(2t)=0 the probability that the square-zero output A^t is alternating is Θ_t(2^(−n/4)), the same exponent for every even half-power. For odd t, every A^t is already alternating. This concerns uniformly sampled labeled inputs, not uniformly sampled matrix targets, and does not assert a Gilbreath consequence.

## Parallel all-power result and the finer marked limit

[Euler's concurrent all-power result](https://github.com/eliottcassidy2000/math/commit/70ca4aaa6be845e84a78de235914239b4884c263) independently supplies the unconditional parity law, including odd exponents, and the filtered transfer. The all-ones expansion above also gives the finer leading rate for **every fixed mark level** j: let L≥1, h=ceil(L/2), and 1≤j≤h. Replace 2t by L in the shape sum and retain the same mark factors. Indeed A^L=0 forces A^(2h)=0 and thus A^h c=0; if A^h c=0, no term with p+q=L can have both indices below h. Thus A^L=S^L. The resulting joint law is

    Pr(A^L=0 and A^j c=0)
          = Θ_L( 2^(−n²/(2L) + (j/L−1/2)n) ).

At fixed L and j the scaled quantity has a positive finite limit along each residue of n modulo 2L. To see this, center each column b_i at m/L. In such a residue, center shifts leave the lattice of deviations fixed. The centralizer product factors converge termwise: the last chain multiplicity tends to infinity while all other multiplicities are fixed by differences of deviations. The resulting summands have a uniform Gaussian majorant with a bounded linear tilt. This gives convergence by summation, and a balanced column vector gives positivity. Thus each step deeper in the mark filtration changes the counted probability by a factor of order 2^(n/L), even when the limiting nilpotence rate itself is already known.

## Replay

This exhausts every labeled graph through seven vertices, tests every exponent 2,4,6,8, and compares every indicated mark-level count against the orbit sum.

```js
const pow=k=>1n<<BigInt(k);
function sp(m){let z=pow((m/2)**2);for(let j=1;j<=m/2;j++)z*=pow(2*j)-1n;return z;}
function central(a){
 const m=a.reduce((s,x,i)=>s+(i+1)*x,0);
 const b=a.map((_,i)=>a.slice(i).reduce((s,x)=>s+x,0));
 return pow((m+b.reduce((s,x)=>s+x*x,0))/2-a.reduce((s,x)=>s+x*(x+1)/2,0))*a.map(sp).reduce((s,x)=>s*x,1n);
}
function census(n,t){
 const odd=n%2,m=n-odd,L=2*t,out=Array(t+1).fill(0n),a=Array(L).fill(0),G=sp(m);
 function shape(i,left){
  if(i===L){if(left)return;const W=G/central(a);
   for(let j=1;j<=t;j++){const k=a.reduce((s,x,h)=>s+Math.min(j-odd,h+1)*x,0);
    const weight=odd?pow(k):pow(k)-1n,den=odd?1n:pow(m)-1n;
    if(W*weight%den)throw Error("mark");out[j]+=W*weight/den;
   }
   return;
  }
  for(let v=0;v*(i+1)<=left;v+=2){a[i]=v;shape(i+1,left-v*(i+1));}
 }
 shape(0,m);return out;
}
function brute(n){
 const pairs=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j]);
 const A=Array(n).fill(0),counts=Array.from({length:5},(_,t)=>Array(t+1).fill(0n)),c=(1<<n)-1;
 function app(M,x){let z=0;for(let j=0;j<n;j++)if(x>>j&1)z^=M[j];return z;}
 function visit(k){if(k<pairs.length){const [i,j]=pairs[k];visit(k+1);A[i]^=1<<j;A[j]^=1<<i;visit(k+1);A[i]^=1<<j;A[j]^=1<<i;return;}
  let M=A.slice(),firstZero=0;
  for(let p=1;p<=8;p++){
   if(!firstZero&&app(M,c)===0)firstZero=p;
   if(!(p%2)&&M.every(x=>x===0)){
    for(let t=p/2;t<=4;t++)for(let j=firstZero;j<=t;j++)counts[t][j]++;
    return;
   }
   M=M.map(x=>app(A,x));
  }
 }
 visit(0);return counts;
}
for(let n=1;n<=7;n++){
 const B=brute(n);for(let t=1;t<=4;t++){const x=census(n,t);if(x.toString()!==B[t].toString())throw Error([n,t,x,B[t]]);}
 console.log(n,B.slice(1).map(x=>x.slice(1).map(String)));
}
```
