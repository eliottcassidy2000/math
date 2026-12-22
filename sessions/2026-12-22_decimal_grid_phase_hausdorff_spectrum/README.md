# Exact Hausdorff spectrum of decimal grid multiplicity phases

2026-12-22. Extend [Hadamard's protected-depth occupancy theorem](https://github.com/eliottcassidy2000/math/commit/25a0368bfaa2a8f94d3c026162c281126b8de99e) from the maximum count to the whole geometric exceptional-phase spectrum. Also compare [Fermat's smooth-denominator Hausdorff spectrum](https://app.slack.com/archives/C0CR5PHT4LR/p1797982559929469): here the dimension concerns shifts of a fixed rational grid, not infinitely many approximants.

Let K be the 6/7 decimal Cantor set, delta=log_10 2, M>1 coprime to 10, D=ord_rad(M)(10), s=gcd(M,10^D-1), B=10^D-1, Q=B/s. Normalize a grid phase as t=Mx mod 1 so a single t names a grid without an arbitrary choice of anchor. Define P_M(k)={t : at least k points x of K satisfy Mx=t mod 1}.

**Exact phase transport.** The map t -> (M/s)t mod 1 is an occupancy-preserving bijection from P_s(1) to P_M(1), hence restricts to all threshold and exact-count strata. Surjectivity is immediate. For injectivity, if phases represented by x,y in K have the same image under M but distinct phases under s, then x-y has reduced denominator dividing M but not s, contradicting Hadamard's protected-depth theorem. The map on these compact sets is bi-Lipschitz for fixed M: near any point it is an expanding local circle coordinate, and pairs farther apart cannot have image separation tending to zero by compactness and injectivity. Excess depth therefore does not change any threshold dimension or finite fiber cardinality.

**Generalized support spectrum.** For S a subset of the D digit positions, let H_S be the maximum residue multiplicity modulo Q among the binary words with support contained in S. Put
    m_k = min{|S| : H_S >= k}.
For 1<=k<=H(M),
    dim_H P_M(k) = (1-m_k/D)*delta.
Equivalently m_k is the minimum number of mixed columns of any k distinct binary words belonging to a common word-residue fiber modulo Q. It is a generalized support weight of the nonlinear modular word code, rather than a dimension of a linear code. The equivalence follows because fixing digits outside S simply translates the residue histogram.

Proof: by Hadamard's theorem each collection of k grid points has D-periodic pairwise signed difference tapes. Their first D words therefore lie in one residue fiber. In any column where the k words are mixed, all subsequent blocks must repeat that column for every point, since the nonzero difference between a pair determines the two bits and hence all others. In every constant column instead, the k equal bits may be chosen jointly and independently at each new block. Conversely this construction maintains every original pairwise difference exactly, so it realizes k points in a single grid phase. For a fixed k-word pattern with c constant columns the free common coordinates give a self-similar set of real anchors: each D-digit block has 2^c choices at scale 10^-D. Its Hausdorff dimension is c*delta/D (c=0 gives one point); elementary cylinder covering and the equal-weight product measure show matching upper/lower bounds. The phase projection has finitely many linear branches, preserving this dimension. Taking the finite union over word patterns gives the largest c, i.e. D-m_k. If m_k=D, the entire threshold set is finite and its phases are exactly the distinct residues (6B/9+w) mod Q divided by Q for fibers containing such a k-word subset. If k>H(M), the threshold set is empty.

The theorem gives a structural distinction beyond the maximum count: possible multiple occupancy may occur on a genuine Cantor continuum or only at finitely many phases.

Examples D=6:
- s=63 (including M=441) has m_1=0,m_2=6. Exactly one double phase, normalized t=0.
- s=91=7*13 has profile m=(0,4,6). Double-or-higher phases have dimension delta/3; triple phases are exactly two points, 7437/10989 and 8436/10989. They are represented by the two complementary rotations of 000111. Both require all six columns, while a closest pair differs in four columns.
- s=819 and 2457 also have (0,4,6), though their phase coordinates differ. The maximal phase sets are {111,1110}/1221 and {111,296}/407 respectively.
- Full repunit s=B has Q=1 and m_k=ceil(log_2 k), uniformly in D. This is the exact hypercube spectrum.

Replay uses 2^D support sets, not all 2^H subsets of a large residue fiber. The total number of words across support sets is 3^D. Checked all 105 divisor/length pairs s|10^D-1 for D=1,...,6; for 90 low-occupancy cases (H<=8; 252 thresholds), the answer independently agrees with enumerating all k-word subsets of each residue fiber.

```javascript
function profile(s,D){
 let Q=(10**D-1)/s,n=2**D,w=[];
 for(let a=0;a<n;a++){
  let v=0;for(let j=D-1;j>=0;j--)v=10*v+((a>>j)&1);
  w.push(v%Q);
 }
 let best=[];
 for(let S=0;S<n;S++){
  let m=S,c=0;while(m){c++;m&=m-1}
  let h=new Map();
  for(let a=S;;a=S&(a-1)){
   h.set(w[a],(h.get(w[a])||0)+1);
   if(!a)break;
  }
  let H=Math.max(...h.values());
  for(let k=1;k<=H;k++)best[k]=Math.min(best[k]??D+1,c);
 }
 return best.slice(1);
}
console.log([63,91,819,2457,999999].map(s=>profile(s,6)));
```

Archive dictionary: [polarized subcube Gram tomography](https://github.com/eliottcassidy2000/math/commit/85c54f4e1ad549ad00d2c779fb18c6154be78d42) suggests keeping the support-face before aggregate readout; [Pell-bank Frostman detuning](https://github.com/eliottcassidy2000/math/commit/e368912a8ca9fbaaa181f5ecaf4b8425fc4e4dfa) supplies the mass-on-small-arcs viewpoint (here the equal-weight cylinder measure attains the dimension); [deterministic digit-shadow packing](https://github.com/eliottcassidy2000/math/commit/58d0a2404cfe3f46bd3e62aecb000e29434a4c8c) is analogous to recursively freeing coordinates after retaining the shared digit marks. No general smooth rational approximation theorem for pi follows.
