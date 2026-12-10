# Spectrally invisible Hamiltonian-path gaps grow exponentially even in strong tournaments

December 10, 2026. The [six-vertex spectral collision](tournament_clock_spectral_collapse_order_six_20261210.md) does not stay a small-board exception. For every k≥1 there are strongly connected tournaments on 6k+2 vertices with matching raw and centered skew spectra, matching score multisets, and matching two-bank covariance and projected-precision spectra, but with path counts
    304^k + 25^k      and      336^k + 33^k.
Their ratio grows exponentially; even a bounded-factor estimate of H cannot be recovered from the combined spectral summaries.

## Spectral gluing with the height direction retained

Let S,T be the two six-vertex skew matrices. The raw spectrum and the spectrum after compression to 1^⊥ agree. The resolvent cofactor identity in the six-vertex note therefore shows that their vector spectral measures at e=1/sqrt(6) agree. In fact there is a real orthogonal U with Ue=e and USU^T=T. To see this, decompose each space into the eigenspaces of −S² or −T². Their dimensions agree, and on each space the projection of e has the same norm by the scalar spectral measure. On the kernel use an arbitrary orthogonal isometry mapping the two projections. On an eigenspace of positive eigenvalue λ², the normalized skew operator is an orthogonal complex structure. Regard the space as complex Euclidean, choose a unitary isometry sending the respective projections to each other (also when their norm is zero), and regard it as real orthogonal. The direct sum gives U. This is stronger than cospectrality and is exactly suitable for modular gluing.

Now make A an ordered join of k copies of the first tournament, with all arcs pointing from earlier to later copies. Make A' similarly from the second. Add two singletons b,c and orient A→b→c→A to produce G, with G' analogous. Cross-copy skew blocks are signed all-ones matrices, fixed by U on either side. The block-diagonal isometry using U per copy and identity on b,c fixes the global all-ones vector and conjugates the full skew matrices. Raw and centered spectra follow, as do both covariance models and projected precisions by applying this isometry on both banks. The score multisets match since the internal score lists match, and each vertex in a given copy gets the same external contribution. Both G and G' are strongly connected: b and c enable a return from any vertex of the big module to any other.

## Two connector vertices create exactly a path-cover polynomial

For a tournament D let H(D) count Hamiltonian paths, with H(empty)=1, and define
    L(D)=sum_(S⊂V(D)) H(D[S]) H(D[V(D)−S]).
This counts two ordered vertex-disjoint paths covering the board, allowing empties. In an ordered join, an induced Hamiltonian path uses the blocks in their fixed order, so both H and L multiply over the blocks. In G, vertex b can be immediately followed only by c, unless b ends the path. If b ends it then c must start it (its only possible predecessor would be b), giving c A b and H(A) choices. Otherwise there is the segment b c, and the parts on either side of it are exactly an ordered two-path cover of A. Therefore H(G)=L(A)+H(A). For the base tournaments, the same subset DP as in the spectral note gives (H,L)=(25,304) and (33,336).

```js
function profile(n,mask){
 const S=Array.from({length:n},()=>Array(n).fill(0)); let p=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){S[i][j]=(mask>>p++&1)?1:-1;S[j][i]=-S[i][j];}
 const dp=Array(n*2**n).fill(0),H=Array(2**n).fill(0);H[0]=1;
 for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;
 for(let a=1;a<2**n;a++)for(let i=0;i<n;i++)if(dp[a*n+i]){
  H[a]+=dp[a*n+i];
  for(let j=0;j<n;j++)if(!(a>>j&1)&&S[i][j]>0)dp[(a|1<<j)*n+j]+=dp[a*n+i];
 }
 const A=2**n-1;
 return [H[A],H.reduce((s,x,i)=>s+x*H[A^i],0)];
}
if(JSON.stringify([profile(6,89),profile(6,145)])!==JSON.stringify([[25,304],[33,336]]))throw Error("cover counts");
```

This amplification depends on retaining the marked global height direction in the spectral equivalence, not just on duplicating arbitrary cospectral blocks. It does not claim a pair with identical labeled centered Gram matrices.
