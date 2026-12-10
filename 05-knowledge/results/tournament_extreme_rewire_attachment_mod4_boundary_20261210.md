# One old extreme reversal moves the mod-four zero-bias clock

December 10, 2026. Combines the [6–12–24 attachment law](tournament_attachment_mod4_gauss_sum_and_transitive_period_20261210.md) with the [one-old-rewire construction](https://github.com/eliottcassidy2000/math/commit/2aa52102e5796cd342fa9cfd1257d6f4e08510a9). In the simplest backbone the effect is a four-coordinate boundary defect, not a change to the bulk transfer. This is an exact modular result, not a guarantee of binary children.

Use old labels \(0,\ldots,n-1\) with the upward transitive orientation and \(n\ge6\). Flip only the extreme arc \(0\to n-1\). Let \(Q\) be the old attachment cut divided by the increment scale 2 as in the preceding note, reduced modulo 2, and \(\widetilde Q\) the corresponding form for the rewired parent. Then
\[
 \widetilde Q(x)-Q(x)=(1+x_0)x_{n-3}+(1+x_2)x_{n-1}
 \quad \text{in } \mathbb F_2.
\]
Thus its polar matrix changes by exactly two disjoint edges, a perturbation of rank four. Both parents have \(H\equiv1\pmod4\) for these sizes, since their H values are 1 and \(2^{n-2}+1\).

## Paired optional vertices cancel

In the even-path cut representation, all complementary Hamiltonian factors are odd. Modulo 2 it suffices to count even-order directed paths. The only old paths lost are those using \(0\to n-1\), hence just that single two-vertex path. New ones use \(n-1\to0\) and consist of two increasing runs around it.

For fixed new path endpoints \(j,i\), an optional old vertex may fit the first run, the second, or both. A vertex that fits both has, modulo 2, only the omitted choice: its two included choices cancel in either order-parity class. Write s for the number of vertices fitting just one run, and e for the number of required vertices including distinct endpoints and the flipped pair. The even-order contribution is 1 when \(s=1\), or when \(s=0\) and e is even; it is 0 when \(s\ge2\), or \(s=0\) and e is odd. This also yields a simple pair-by-pair test for flipping **any** edge of a transitive parent: for its two candidate orientations, use the allowed increasing intervals on either side of the seam and exclude the mandatory vertices.

For the extreme edge \(b=n-1\) the reversed path \(b\to0\) contributes 1 and cancels the deleted old entry in the symmetric weight. For one internal endpoint and one extreme, the only further directed entries that change are \(b\rightsquigarrow2\) and \(n-3\rightsquigarrow0\): their required length is three, so they need exactly one optional vertex. For two distinct internal endpoints i,j, the singly eligible count is \(s=n-3-|i-j|\), in either direction. Thus their directed parities both change exactly on the three unordered pairs
\[
   \{1,n-2\},\quad\{1,n-3\},\quad\{2,n-2\}.
\]
Those changes cancel upon symmetrization, but affect the linear row sums. Taking all row toggles, including deletion of \(0\to b\) and insertion of \(b\to0\), the net linear correction is \(x_{n-3}+x_b\). The only quadratic corrections are \(x_0x_{n-3}+x_2x_b\), as claimed.

## Exact bias after the reversal

Let \(\widetilde S_n=\sum_x(-1)^{\widetilde Q(x)}\). Fix the first three bits; use the four-state transitive transfer on the middle; the last three steps use extra fields at positions \(n-3\) and \(n-1\) governed by those fixed initial bits. Adding 12 vertices only inserts \(T^{12}=-64 I\) in the unchanged middle, so \(\widetilde S_{n+12}=-64\widetilde S_n\). The bases \(n=6,\ldots,17\) are
\[
\begin{array}{c|rrrrrrrrrrrr}
n&6&7&8&9&10&11&12&13&14&15&16&17\\\hline
\widetilde S_n&8&16&32&32&32&64&64&0&0&0&-256&-512 .
\end{array}
\]
For example the table is computed exactly by the following recurrence, where the returned integer is the numerator of the bias and the probability of a \(1\bmod4\) child is \((1+2^{-n}\widetilde S_n)/2\).

~~~js
function bias(n){
  let S=0n;
  for(let head=0;head<8;head++){
    const a=head&1,b=head>>1&1,c=head>>2&1;
    let v=[0n,0n,0n,0n];
    v[2*b+c]=((b+a*b+a*c+b*c)&1)?-1n:1n;
    for(let p=3;p<n;p++){
      const u=[0n,0n,0n,0n];
      for(let i=0;i<2;i++)for(let j=0;j<2;j++)for(let z=0;z<2;z++){
        const field=i+j+(p===n-3?1+a:0)+(p===n-1?1+c:0);
        u[2*j+z]+=v[2*i+j]*((z*field)&1?-1n:1n);
      }
      v=u;
    }
    S+=v.reduce((s,x)=>s+x,0n);
  }
  return S;
}
const target=[8,16,32,32,32,64,64,0,0,0,-256,-512];
for(let n=6;n<=17;n++)if(bias(n)!==BigInt(target[n-6])||bias(n+12)!==-64n*bias(n))
  throw Error('rewire clock');
~~~

The unrewired backbone is unbiased at sizes \(9,10,11\bmod12\); the extreme rewire replaces those zero classes by \(1,2,3\bmod12\) (for \(n\ge6\)). At order 12 it reverses the sign outright. The bulk 12-antiperiod survives, while the marked boundary chooses which classes and which side of the bias are seen.
