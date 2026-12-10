# Nine sites suffice for a chiral block of unbounded linked blindness

The [global parity construction](slack_seminar_linked_deletion_exact_unbounded_blind_depth_20261210.md) can use a **nine**-site block instead of eleven. For every \(r\ge3\) this yields inequivalent dependency codes of length \(9r\), dimension \(4r\), and minimum distance four. Their named deletion ledgers are identical for all fewer than \(r\) marks; one mark in each block separates them exactly.

Let masks be integers on nine bits, least significant bit first. Set
\[
H=\langle394,116,277\rangle,\qquad U=36+H,\quad V=10+H,\quad W=36+10+H
\]
with addition in the binary vector space (XOR for masks). These four cosets are distinct. Their unmarked weight polynomials are
\[
P_H=1+4z^4+2z^6+z^8,\qquad
P_U=P_V=2z^2+2z^4+4z^6,\qquad
P_W=6z^4+2z^6.
\]
No coordinate permutation can exchange \(U\) and \(V\), even without the requirement that it preserve \(H\): the single-deletion ledger \(2z^2+2z^4\) occurs at three coordinates in \(U\) and none in \(V\). Deleting coordinate 1 (zero based) specifically gives \(P_{U,1}-P_{V,1}=z^2-z^6\).

Make \((0,0),(0,1),(1,0),(1,1)\) denote \(H,W,U,V\), respectively. As in Hadamard's construction, take a common first bit \(\iota\) across \(r\) blocks and impose second-bit parity \(\epsilon\iota\) for \(\epsilon=0,1\). This defines linear codes of dimension \(3r+r=4r\). Their marked differences factor as the product of \(P_{U,S_j}-P_{V,S_j}\) over the blocks, for any common mark set with block portions \(S_j\). If fewer than \(r\) sites are marked, an untouched block makes this product zero. Taking coordinate 1 in every block gives \((z^2-z^6)^r\), nonzero.

The weight-four support hypergraph recovers the blocks intrinsically. A word with \(\iota=1\) has weight at least \(2r>4\). A word with \(\iota=0\) outside \(H^r\) must have at least two \(W\) blocks, hence weight at least eight. Within each block the three displayed generators are weight-four sets forming a connected covering of the nine sites. Thus any code equivalence has to permute the blocks, preserving each copy of \(H\), and induces a coset map. It fixes \(W\) by minimum weight and cannot exchange \(U,V\) by their marked ledgers. This cannot change the global parity constraint. These are genuine affine-configuration collisions, not permutations of the same configuration. No minimality for nine sites per block is claimed.

## Eight-word replay

~~~js
const H=[394,116,277].reduce((s,g)=>s.concat(s.map(x=>x^g)),[0]);
const wt=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
function P(s,j=null){
  const a=Array(10).fill(0);
  for(const h of H){const x=s^h;if(j===null||!(x>>j&1))a[wt(x)]++;}
  return a.map((v,i)=>v?i+":"+v:"").filter(Boolean).join(" ");
}
for(const s of [0,36,10,36^10])console.log(P(s));
for(const s of [36,10])console.log(Array.from({length:9},(_,j)=>P(s,j)));
~~~
