# Binary selector marks for the dyadic scalar inverse

The [integer-valued binomial repair](https://github.com/eliottcassidy2000/math/commit/10d81c00aa7d0f0645889384cdc750561a5848af) gives one extra coupled read at the original modulus. There is also a simple binary repair, with an exact classification of which bits work.

Fix M=2^J≥4 and let f:Z/M→{0,1}. Observe the joint law of (U,W,V), where U=∑S_i, W=∑w_i S_i, and V=∑f(w_i)S_i, with independent local scalar variables S_i=X_i²+Y_iZ_i. All three streams are read modulo M. Then **every multiplicity is recoverable at that same modulus if and only if**

    f(w+M/2) = 1-f(w) for every w.

Thus exactly 2^(M/2) selectors work, including the highest bit in the standard residue interval. This is a one-bit *coefficient* per input weight, not a claim that reading V only modulo two suffices. The weights are recovered as residues, or as integers if a fixed length-M window is known.

## Proof and nonadaptive query bound

If a same-color antipodal pair exists, the [six-weight binary alias](https://github.com/eliottcassidy2000/math/commit/0fa5461f76ebaf820b36143555839eeae79e2cd0) on that pair stays an alias: on the pair V is either zero or exactly U, and the original (W,U) laws agree.

Conversely let the colors be antipodal transversals D₀,D₁. Set U₀=U−V and U₁=V. Choose an anchor x in D₀ and an anchor y in D₁. The Fourier coefficient of W−xU₀−yU₁ is the product

    ∏_(w∈D₀) φ(w−x)^m_w  ×  ∏_(w∈D₁) φ(w−y)^m_w.

No factor vanishes, because neither color has an antipodal pair, whether or not all its labels occur. Its negative base-2 log squared magnitude is L₀m₀(x)+L₁m₁(y), with the [invertible dyadic distance matrix](https://github.com/eliottcassidy2000/math/commit/0fa5461f76ebaf820b36143555839eeae79e2cd0) on each entire color. Fix x₀,y₀. Read the anchor grid just on x×{y₀} and {x₀}×y, M−1 probes in all. Subtract the shared anchor to obtain each color's distance data up to a constant. Read each color's total n_i from the pure conductor-4 coefficient of U_i, whose squared magnitude is 2^(-5n_i). Solve its distance equations and total.

Uniqueness after subtracting the shared anchor is direct: a homogeneous difference z has zero coordinate sum and L_i z constant. Hence zᵀ L_i z=0; the singleton partition makes this form strictly negative on every nonzero zero-sum vector, so z=0. The decoder uses M+1 nonzero magnitudes, nonadaptively and without any support census. Choosing the high bit yields a fixed lower-versus-upper-half splitting; other transversals work equally well. No polynomial representation or lift of the binary function is needed.

## Finite cross-check

This checks the anchored rank for every valid coloring at M=4,8,16, giving 4,16,256 valid partitions respectively (ordered by their color labels). The proof above supplies exact rank independently of the numerical elimination in the replay.

~~~js
function verify(M){
 const H=M/2,J=Math.log2(M);
 const v=x=>{x=(x%M+M)%M;if(!x)return J;let t=0;while(!(x%2)){x/=2;t++;}return t;};
 const D=(u,w)=>u===w?0:3*(J-v(u-w))-1;
 function rank(A,n){let r=0;for(let k=0;k<n;k++){
  const p=A.findIndex((z,i)=>i>=r&&Math.abs(z[k])>1e-7);
  if(p<0)continue;[A[r],A[p]]=[A[p],A[r]];
  for(let i=r+1;i<A.length;i++){let z=A[i][k]/A[r][k];for(let j=k;j<n;j++)A[i][j]-=z*A[r][j];}r++;
 }return r;}
 let nGood=0;
 for(let mask=0;mask<2**M;mask++){
  if(Array.from({length:H},(_,i)=>!( (mask>>i ^ mask>>(i+H))&1 )).some(Boolean))continue;
  nGood++;
  const groups=[0,1].map(c=>Array.from({length:M},(_,i)=>i).filter(i=>((mask>>i)&1)===c));
  for(const g of groups){
    const A=[[...g].fill(1),...g.slice(1).map(x=>g.map(w=>D(x,w)-D(g[0],w)))];
    if(rank(A,H)!==H)throw Error('rank');
  }
 }
 if(nGood!==2**H)throw Error('count');
 return nGood;
}
console.log(verify(4),verify(8),verify(16));
~~~
