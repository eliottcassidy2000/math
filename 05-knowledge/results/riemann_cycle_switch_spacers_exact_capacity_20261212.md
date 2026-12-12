# Fixed spacers give an exact capacity law for interlaced switch charts

2026-12-12 · **PROVED**. This extends the [binary interval-switch capacity](https://github.com/eliottcassidy2000/math/commit/2fc7c3ca8a93da9e8a6a1be32c7c569b6faa5151), not the unrestricted permutation maximum.

Use \(m\) switches between the pairs \((x_i,y_i)\) in the order \(x_1\ldots x_m y_1\ldots y_m\). Insert arbitrary fixed, distinctly labelled spacers. A seam between indices \(i,i+1\) means that at least one spacer lies between the corresponding \(x\)'s or the corresponding \(y\)'s. If these seams divide the indices into runs of lengths \(\ell_1,\ldots,\ell_b\) and \(L=\max \ell_i\), then the largest compatible family of switch words has size
\[
 \boxed{\,2^{m-L} A_2(L,3)\,}.
\]
For example, one spacer at the center of one sheet gives two runs of seven at \(m=14\). The resulting chart on 29 gaps has exactly **2,048** compatible orders; without a seam even an arbitrary nonlinear code on 14 switches has at most \(\lfloor2^{14}/15\rfloor=1,092\).

## Geometry: exactly which switch differences clash

Normalize one order to the identity by relabelling. The other order is the involution swapping the pairs in the XOR support \(S\). A clash is a common interval of positions and values with a nonempty first block \(B\) whose images are all above the images of the nonempty last block \(A\). The value interval need not be in the original position.

We claim that a clash occurs iff \(S\) is a nonempty interval of indices lying within one seam run. Sufficiency: if the two active endpoint strips are contiguous, the involution exchanges them and fixes every position between. The entire interval from the start of the left strip to the end of the right strip is a common interval; cutting after the left strip witnesses the reversal.

For necessity, call positions active when they are moved by the involution. Delete all fixed positions in both the position and value orders. The active permutation on \(2|S|\) sites has its upper half followed by its lower half, each increasing.

* If \(B,A\) both contain active positions, compress the common interval and its image to active sites. Both compress to intervals. The compressed split has to be between the two increasing halves; otherwise an increasing pair straddles the split. A suffix of the upper half and a prefix of the lower half can have consecutive values only if both halves are full. Thus \(B,A\) contain all active left and right endpoints respectively. A fixed position between two active left endpoints would be in \(B\), but its value would lie between values in the image of \(A\), contrary to reversal. The same argument rules out fixed positions between active right endpoints.
* If \(B\) has no active positions, it is a fixed interval. Every position of \(A\) must move left, since a fixed position there would have too high an image. The contiguous right strip \(A\) maps to the equally long contiguous strip just before \(B\), as the images of \(A\) together with \(B\) must be consecutive. No other active pair can be present: an earlier pair has its right endpoint between the two strips, in the fixed interval \(B\); a later pair has its left endpoint there. This uses that all left endpoints precede all right endpoints and the two orders of endpoints agree. If \(A\) instead is fixed, reflect both position and value orders and apply the same argument.

Hence both active strips must be contiguous. This is equivalent to \(S\) being consecutive and crossing no spacer seam. The argument explicitly covers translated common intervals.

## Geometry to exact coding capacity

In each run separately take the binary boundary and puncture one exterior boundary coordinate, giving a linear bijection to \(\mathbb F_2^{\ell_i}\). A nonempty interval flip in that run maps to a change of Hamming weight 1 or 2. Thus the conflict graph is the Cartesian product of the length-\(\ell_i\) binary Hamming graphs with conflicts at distance 1 or 2: **one** factor changes by such a distance, while all the other factors stay fixed.

Fix the other factors and slice a longest factor. Its capacity is \(A_2(L,3)\), giving \(2^{m-L}A_2(L,3)\) as an upper bound. For equality, pad every punctured factor to length \(L\) by zeroes, and require the XOR of the padded factors to lie in any optimal length-\(L\), distance-three code. No conflict can survive this test, as it would change the XOR by weight 1 or 2. For each assignment to all but a longest factor, exactly \(A_2(L,3)\) choices remain. This works for nonlinear codes too.

With \(N\ge2m\) total gaps and \(m\) fixed switches, the best spacer placement gives \(b=\min(m,N-2m+1)\) runs, as equally sized as possible, so \(L=\lceil m/b\rceil\). Each seam costs at least one spacer and any prescribed seams are achievable on just one sheet. The normalized density \(A_2(L,3)/2^L\) cannot increase with \(L\): slice on one coordinate to get \(A_2(L+1,3)\le2A_2(L,3)\). Thus balanced placement is optimal among these charts; moving to arbitrary chord matchings or arbitrary gap permutations is a separate problem.

## Dictionary and three independent archive links

* The physical objects are labelled ordered gaps; moves are fixed interlaced swaps. The carrier of the forbidden pair is the Cartesian product of Hamming-distance-two conflict graphs, not the ordinary tournament metagraph. Fixed labels are the sidecar: simply puncturing the *physical spacers* forgets the seams and creates artificial clashes. The concrete test is the two length-seven runs above; changing the value of the single fixed spacer is harmless provided it remains in the same ordered slot.
* [Two-axis p-state tournament metagraph](https://github.com/eliottcassidy2000/math/commit/dcb2eedecf4e423f180275872efeeeb1f747a842): edits and physical support are different operations. A fixed site changes no switch coordinate, yet changes the support of a permissible conflicting interval.
* [Reflected Paley adaptivity gap](https://github.com/eliottcassidy2000/math/commit/0ee2b9fb587c6f5665819bd7d60f6ca0ce3ee7f3): the readout matters more than the raw number of marks. Here a single pooled XOR retains enough for exact capacity, because a conflict changes precisely one factor; no such inference is made for arbitrary simultaneous multi-factor errors.
* [Asymmetric reflection bridges for even-uniform loose cycles](https://github.com/eliottcassidy2000/math/commit/8a20f27d69abbe958606c7d47ce5913fada5a743): a local placement can change which interval constraints interact across two sheets. The switch construction needs a spacer in only one of the two sheets per seam; this analogy does not translate the loose-cycle coloring theorem.

### Finite replay

Checks 18,042 nonzero relative words over every interior spacer mask with \(m\le5\), including the between-sheet slot. It tests all contiguous position intervals for every possible reversed split. Exterior or repeated spacers are not needed in this finite test; the proof allows both.

~~~js
function ok(p){
 for(let i=0;i<p.length-1;i++)for(let j=i+1;j<p.length;j++){
  let a=p.slice(i,j+1);if(Math.max(...a)-Math.min(...a)!==j-i)continue;
  for(let s=1;s<a.length;s++)if(Math.min(...a.slice(0,s))>Math.max(...a.slice(s)))return false;
 }return true;
}
let checked=0;
for(let m=1;m<=5;m++)for(let g=0;g<1<<(2*m-1);g++){
 const L=[], R=[],N=2*m+g.toString(2).replace(/0/g,"").length;
 let pos=0;for(let i=0;i<2*m;i++){(i<m?L:R).push(pos++);if(g>>i&1)pos++;}
 for(let d=1;d<1<<m;d++){
  checked++;
  let S=[],p=Array.from({length:N},(_,i)=>i);
  for(let i=0;i<m;i++)if(d>>i&1){p[L[i]]=R[i];p[R[i]]=L[i];S.push(i)}
  let a=S[0],b=S.at(-1);
  let predicted=S.length===b-a+1&&L[b]-L[a]===b-a&&R[b]-R[a]===b-a;
  if(predicted===ok(p))return {m,g,d,L,R,p,predicted};
 }
}
return checked;
~~~
