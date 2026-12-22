# Hamming reference stars: the first impossible volume-optimal phase bank occurs at rank four

Continue [multi-prime star/DNF equivalence](https://github.com/eliottcassidy2000/math/blob/68787ebfacafa2ef67835fd77d719ac41f619b52/research/littlewood-gilbreath-joint-residue-star-bank-dnf-exact.md). Set V=F2^r, N=2^r-1, w=2^(r-1), and use all nonzero i in V as the named tape coordinates. The Hamming code C is ker(s), s(x)=sum_i x_i i. Use exactly its words as reference charts; the number of phase tuples equals |C| plus the minimum coordinate-subcube cover of the complement.

**Theorem.** Any such complement cover has at least (1-2^-r)2^w terms. For r=1,2,3 the bound is attained. For every r>=4 it is strictly unattainable. Thus the seven-bit Hamming reference bank has 16+14=30 phase tuples exactly, while for 15 bits it needs at least 2048+241=2289 (volume suggests 2288). This obstruction is a literal binary tournament Gram rank barrier.

## First bound

A subcube disjoint from C fixes some coordinates to a partial tape having no extension to s=0. By elementary linear solvability there is a nonzero z in V whose entire support H_z={i:z dot i=1} is fixed and has odd parity. Indeed the specified syndrome is not in the span of free coordinate vectors; a linear functional annihilating that span and detecting the specified syndrome is a witness. H_z has w coordinates. Thus every allowed subcube has at most 2^(N-w) tapes, yielding the displayed lower bound by volume. Equality forces a partition into subcubes each fixing exactly one H_z to an odd pattern.

## Fourier rigidity of equality

Group the partition into functions g_z, the indicators of all subcubes fixing H_z. They are Boolean and depend only on H_z. They vanish on even H_z parity. Their sum must be exactly 1-1_C (no overlap). Write normalized Walsh coefficients as ghat_z(S). The right side has nonconstant Fourier support only at the H_z, each coefficient -2^-r. Hence ghat_z(H_z)=-2^-r and E(g_z)=2^-r (odd parity).

For each z, H_z meets any distinct H_y in w/2 points. Therefore any proper subset S of H_z with |S|>w/2 is contained in no other H_y; its coefficient must be zero by Fourier equality. Odd parity gives ghat_z(S)=-ghat_z(H_z minus S). All strict nonempty subsets of size <w/2 vanish as well. For size w/2, a nonzero coefficient is possible only on an intersection H_z cap H_y (otherwise the coefficient has no other summand). Thus g_z has support only on restrictions of linear coordinate functions i -> y dot i on H_z, including constant-zero and constant-one restrictions. Equivalently it depends only on

    B_z(x)=sum_(i in H_z) x_i i in V.

These i span V, so B_z is uniform on V under uniform independent tape bits. The mean 2^-r and Boolean property force exactly one fiber: g_z(x)=1[B_z(x)=b_z], with z dot b_z=1.

## Tournament rank obstruction

Define M(x)=sum_i x_i i i^T, a symmetric r-by-r binary matrix. Then B_z(x)=M(x)z. Every symmetric matrix occurs, since e_i e_i^T give diagonal basis matrices and (e_i+e_j)(e_i+e_j)^T plus the corresponding diagonals gives each off-diagonal symmetric basis matrix.

For distinct z,y, equations Mz=b_z, My=b_y are simultaneously solvable by a symmetric matrix iff z dot b_y=y dot b_z: necessity is symmetry, sufficiency follows by extending z,y to a basis and prescribing the first two columns in the congruence chart, which imposes just this compatibility condition. Disjointness therefore requires z dot b_y + y dot b_z=1 for all distinct nonzero labels. Define A_(z,y)=z dot b_y over F2. Its rank is at most r, but A+A^T=J+I on 2^r-1 labels, of rank 2^r-2. So 2^r-2<=2r, impossible for r>=4.

Conversely any such b_z satisfying the diagonal and pair conditions produces precisely 2^(w-r) odd H_z fixed patterns per z, disjoint across z. The total volume equals the full complement, so they partition it. For r=1 choose b_1=1, for r=2 choose b=(1,3,2) with nonzero vectors encoded as bit masks 1,2,3. For r=3 an exact witness found by a 14-term cover replay is b=(1,7,2,5,6,3,4). These values satisfy every pair condition. The following tiny verifier checks both certificates and the complete r=3 tape cover:

```js
const dot=(a,b)=>(a&b).toString(2).split('1').length%2===0?1:0;
for(const [r,B] of [[1,[1]],[2,[1,3,2]],[3,[1,7,2,5,6,3,4]]]){
  const N=(1<<r)-1;
  for(let z=1;z<=N;z++){
    if(dot(z,B[z-1])!==1)throw Error('diagonal');
    for(let y=z+1;y<=N;y++)
      if((dot(z,B[y-1])^dot(y,B[z-1]))!==1)throw Error('seam');
  }
  for(let x=0;x<(1<<N);x++){
    let s=0,count=0;
    for(let i=1;i<=N;i++)if(x>>(i-1)&1)s^=i;
    for(let z=1;z<=N;z++){
      let b=0;
      for(let i=1;i<=N;i++)if((x>>(i-1)&1)&&dot(z,i))b^=i;
      count+= +(b===B[z-1]);
    }
    if(count!== +(s!==0))throw Error('cover');
  }
}
```

## Archive proof transfers

- [Golay Rule90 centroid clock](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/research/heraclitus_first_42_rule90_golay_centroid_clock.md): treat syndrome charts and literal physical tape coordinates separately; here the genuine Hamming syndrome defines reference words, not a quotient of an unrelated prime tape.
- [S248 module-code observer theorem](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/session248_recursive_symmetry_20261110/observers/PROOF.md): exact dual-code Fourier support restricts what a module observer can see. Here it forces every optimal subcube selector to factor through B_z.
- [Binary Frobenius seam additive address rank](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/research/binary_seam_tournament_lift_and_additive_address_rank_bound.md): the q-2 versus 2r polar-rank obstruction reappears literally as A+A^T. Unlike the prior conditional geometry, the Hamming subcube equality forces the necessary common linear frame by Fourier rigidity.

All residue-star charts can be made locally admissible simultaneously by the CRT construction in the earlier dictionary. No actual prime adjacency or general tight cost above rank three is claimed.
