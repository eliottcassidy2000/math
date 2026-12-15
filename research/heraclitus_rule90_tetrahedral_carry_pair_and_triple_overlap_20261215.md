# Four marked vertices distinguish pairwise and triple Sierpiński overlap

[Wolfram's original Rule 90 construction](https://content.wolfram.com/sw-publications/2020/07/cellular-automata-self-organizing-systems.pdf#page=3) gives the binomial parity rule. The repo's [Gauss windows](https://github.com/eliottcassidy2000/math/blob/3649167a5808803a39d7bdef0c399379861f0b3a/research/gauss_pascal_sierpinski_phase_staircases_spheroids_20261214.md) count phase-colored occupied cells, and the [dense depth-127 Collatz comparison](https://github.com/eliottcassidy2000/math/blob/3649167a5808803a39d7bdef0c399379861f0b3a/research/collatz_dense_rule90_overlap_rational_center_depth127_20261214.md) uses one fully occupied row. Here we count pair and triple overlaps **across all rows** up to a dyadic time on the infinite line.

For the centered Rule 90 impulse the time-t support consists of positions 2j−t with j a binary submask of t. In sheared coordinates (t,j), all rows 0≤t<2^m contain 3^m ones in total. Physical shifts considered below are even: one unit in j means two physical sites; impulses separated by an odd physical distance have disjoint parity supports.

## The marked tournament

Start with the transitive tournament on named vertices 0,1,2,3. At a cell label the reference vertex 0 with bit zero and vertices 1,2,3 with the three impulse occupation bits. Flip the arcs crossing the cut between differently labeled vertices. A nonreference edge reads the XOR of its two occupation bits, and a reference edge reads the individual bit. The flip mask is a cut: the XOR around each triangle is zero. Complementing all four labels leaves the cut unchanged; keeping the reference fixed makes decoding unique. The unordered tournament type alone is too coarse: labels (0,0,0,0) and (0,0,1,1) both give transitive tournaments, but have respectively zero and two occupied impulses. The anchored flips give all three inputs, including their triple intersection; the three nonreference XORs only recover them up to complement. This is a cut-switching dictionary for labeled tournaments, not a claim about Hamilton-path counts.

## Two impulses: exact binary carry and sharp cancellation

Let C_m(d) count coincident ones between shifts 0 and d, d≥0. Pick j and j+d submasks of t; each bit where either is 1 forces the corresponding bit of t to 1, and each joint-zero bit gives two choices for t. In binary addition of d to j the carry is 0 or 1. With row vectors of state weights and least significant bit first, the transition matrices are
```text
 bit 0: [[3,0],[1,1]]
 bit 1: [[1,1],[0,3]]
```
Start at carry zero and keep final carry zero. The weight 3 on the carry-free equal-bit step is the sum 2+1, not a computation in F₂. The mod-two XOR only happens after the overlap is counted.

Equivalently extend C_m to signed d by evenness and set C_0(d)=[d=0]. Then C_m(2k)=3 C_(m−1)(k) and C_m(2k+1)=C_(m−1)(k)+C_(m−1)(k+1). This also follows directly by splitting the lowest bit of the two submask indices. The Laurent generating polynomial is the product over i<m of (3+z^(2^i)+z^(−2^i)). On fixed positive 2-adic valuation v<m the unique maximum occurs at d=2^v: at the odd step d=1 sees C_(m−1)(0)=3^(m−1), while any odd d≥3 is bounded by twice the preceding positive maximum. Consequently C_m(2^v)=(3^m−3^v)/2, and the unique maximal nonzero overlap is d=1. In the full time slab (both spatial supports included), two distinct same-parity impulses have at least **3^m+1** nonzero XOR cells, attained only at physical separation two. At separation 2^(v+1) there are exactly 3^m+3^v.

For a second-moment check let S_m=sum_d C_m(d)^2 and H_m=sum_d C_m(d)C_m(d+1). Splitting even/odd shifts gives (S_m,H_m)=(11S_(m−1)+2H_(m−1),6S_(m−1)+6H_(m−1)). Starting at (1,0), the growth eigenvalues are (17±sqrt(73))/2, whereas the first moment sum_d C_m(d)=5^m. These are physical-overlap statistics, not the maximum footprint in one straight Gilbreath sibling triangle.

## Three impulses: a four-state transfer and a lossless-mark counterexample

For three shifts 0≤d≤e the actual indices of a common cell are j,j−d,j−e. Each row is invariant under reflection j↦t−j in unshifted coordinates, so equivalently all of y,y+d,y+e must be submasks of t (take y=t−j). Track the two simultaneous carry bits from adding d and e. At each bit choose y_i=0 or 1, compute the other two bits and outgoing carries, and weight the branch 2 exactly when all three output index bits are zero, 1 otherwise. Start and finish at carry (0,0). The four states are just the two outstanding binary carries; the reference marks read which of the three physical copies were present. A single XOR of two inputs cannot tell 00 from 11, and it cannot price the weight difference.

At m=7, shifts **(0,9,62)** and **(0,9,71)** have the same three pairwise overlap counts up to relabeling, **196, 372, 559**, but their triple overlaps are **123 and 127**. In fact swapping the first two impulse labels matches the entire pair-count matrix. The XOR of the three occupied sets has size 3·3^m−2Σ C+4T, where T is the triple overlap. The two XOR masses are therefore **4799 and 4815**. This gives a reason to keep the rooted four-vertex cell rather than replacing it with its three accumulated pair overlaps. The exact digit transfer here is a finite parity model. It does not recover integer Gilbreath magnitudes, prove Chan–Pak, or supply global Frobenius descent. In particular, the [repo's prime-label parity identification](https://github.com/eliottcassidy2000/math/blob/3649167a5808803a39d7bdef0c399379861f0b3a/research/rule90_marked_frobenius_chanpak_profinite_boundary_20261214.md) does not assert that a prime tape is a small set of impulses.

Direct enumeration checked the pair recurrence and the four-state transfer at all ordered shifts through m=7 (11,049 triple fixtures including equal shifts):
```js
function direct(m){
 const N=1<<m, C=Array(N).fill(0), T=Array.from({length:N},()=>Array(N).fill(0));
 for(let t=0;t<N;t++)for(let y=t;;y=(y-1)&t){
   for(let x=t;x>=y;x=(x-1)&t){C[x-y]++;for(let z=x;z>=y;z=(z-1)&t){T[z-y][x-y]++;if(z===0)break;}if(x===0)break;}
   if(y===0)break;
 }
 return {C,T};
}
function pair(m,d){
 let u=1,v=0;for(let i=0;i<m;i++) if(d>>i&1)[u,v]=[u,u+3*v];else [u,v]=[3*u+v,v];
 return u;
}
function triple(m,d,e){
 let V=[1,0,0,0];
 for(let i=0;i<m;i++){
  const W=[0,0,0,0];
  for(let c=0;c<4;c++)for(let y=0;y<2;y++){
   const x=y+(d>>i&1)+(c&1),z=y+(e>>i&1)+(c>>1);
   W[(x>>1)|((z>>1)<<1)]+=V[c]*((y|(x&1)|(z&1))?1:2);
  }
  V=W;
 }
 return V[0];
}
function run(){
 let result=null;let checks=0;
 for(let m=1;m<=7;m++){
  const {C,T}=direct(m),N=C.length;const seen=new Map();
  for(let d=0;d<N;d++){if(C[d]!==pair(m,d))throw [m,d,C[d],pair(m,d)];
   for(let e=d;e<N;e++){if(T[d][e]!==triple(m,d,e))throw [m,d,e,T[d][e],triple(m,d,e)]; checks++;
     if(!d||d===e)continue;
     const k=[C[d],C[e-d],C[e]].sort((x,y)=>x-y).join(',');
     if(seen.has(k)&&seen.get(k)[2]!==T[d][e]&&!result)result={m,k,prior:seen.get(k),current:[d,e,T[d][e]]};
     if(!seen.has(k))seen.set(k,[d,e,T[d][e]]);
   }
  }
 }
 return {checks,result};
}
console.log(run());
```

## The overlap lives on six signed directions

An equivalent bivariate generating rule removes the running carry by keeping two signed differences explicitly. For each bit, subtract the first impulse index bit from the other two. The equal-bit patterns 000 and 111 give the origin with total weight 3. The other six patterns yield (1,0),(0,1),(1,1) and their negatives, each with weight 1. Thus the all-shifts triple-overlap generating polynomial is
```text
product_(i=0)^(m−1) [3 + z^(2^i) + w^(2^i) + (zw)^(2^i) + z^(−2^i) + w^(−2^i) + (zw)^(−2^i)].
```
The coefficient at (d,e) is the triple-overlap count. This is a weighted hexagonal step set dilated along dyadic scales; it is equivalent to the four-state carry computation when only one coefficient is wanted. It gives total triple moment 9^m (alternatively sum over t of 8^popcount(t)). Projecting one coordinate is **not** the unweighted pair overlap: setting w=1 gives local factor 5+2(z+z⁻¹), because at each row the projected pair is weighted by the row size of the third copy. The term at the origin retains an internal distinction that the average step polynomial erases: the all-absent cell permits both time bits while the all-present cell permits only one.
