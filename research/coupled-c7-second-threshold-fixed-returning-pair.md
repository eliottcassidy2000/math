# Independent replay of the second coupled-C7 threshold and the broken-deletion register

Let H(T) count directed Hamiltonian paths in a tournament, and suppose H(T)=7p for prime p distinct from 7, with an automorphism of order 7 having at least two nontrivial orbits. **If p<2,916,837, then p is one of 2,158,693 or 2,163,467.** Both occur on 14 sites. Below this threshold the unique nontrivial strong component is the coupled pair of seven-site orbits, with no additional fixed sites. This is an all-ambient-order reduction, not a claim about one-free-orbit or rigid witnesses.

## Why fixed sites and further orbits have an exact tariff

Two disjoint directed paths can be merged preserving their respective subsequences: repeatedly choose the head of the two remaining paths which beats the other head; when one is exhausted append the other. Each next head is beaten by the last selected (either the next vertex of its own path or the other head). Thus H(T) >= H(T[A]) H(T[B]) for a partition, since the two original paths can be recovered by restriction. In particular H is monotone under arbitrary induced enlargement. This also follows from the positive odd-cycle packing expansion of [Grinberg–Stanley, positive tournament expansion and Theorem 7.1](https://arxiv.org/html/2307.05569): independently choose packs on the two shores.

The strong components of a tournament are linearly ordered and invariant under automorphisms; H factors over them by concatenation. Each nontrivial orbit lies in one component; if two different components contain such orbits, 49 divides H because rotation acts freely on each component's Hamiltonian paths. So all free orbits lie in a single strong component C. Moreover, at least one pair of free orbits has nonconstant cross-displacement set: otherwise the independent rotations give 49|H (including arbitrary fixed sites). This is the [coupling rank criterion](https://github.com/eliottcassidy2000/math/commit/e01f446c3d48a0b806e0558c4e0f702a2b28723c).

Fix such a pair A,B. Each internal circulant is strongly connected (every nonzero step generates the group), and the proper nonempty cross set puts A∪B in one strong component. The exact minimum H(A∪B)/7=671191 is replayed below. If there is a third free orbit, its own internal H is at least 175 (the two seven-site circulant types have H=175 and 189), so p>=175*671191=117458425 by the path merge. Even the weaker factor 25 is enough to exceed the claimed threshold.

Now suppose there are exactly two free orbits and C contains another vertex. All such vertices are fixed by rotation and hence have uniform arcs to each named orbit. Either some vertex c has mixed incidence (A→c→B or B→c→A), or every additional vertex is a uniform dominator L or dominated R relative to A∪B. In the second case, unless there is an arc R→L, the ordered cuts L→(A∪B)→R prevent C from being strong. Thus there is either an induced 15-site chart with a mixed fixed vertex, or an induced 16-site chart with a returning pair (A∪B)→r→l→(A∪B). By H monotonicity, their exact minima below bound every strong enlargement, regardless of how many other vertices it has. Any further SCCs have H=1, because H(C)/7>1 and p is prime.

## Exhaustive finite charts, not an ambient census

Name the two free orbits by Z/7. A mask encodes step/displacement d by 2^d, and A_i→B_j iff j−i belongs to the cross mask. One can swap shores so the cross set has at most three members, then normalize the first internal mask by a common multiplicative rescaling to {4,5,6} or {1,2,4}; these represent the two orbits of the eight sign choices under multiplication by units. The second mask remains arbitrary. Independent cyclic shifts of the two coordinate origins reduce the cross mask to one of nine necklaces of weight 1,2,3. This covers all possibilities, with redundancy harmless. Exactly 144 base charts, 288 mixed-apex charts and 144 returning-pair charts. Exact minima:
 
| chart | min H/7 |
|---|---:|
| 14, cross size 1 | 671191 |
| 14, cross size 2 | 2142099 |
| 14, cross size 3 | 3491667 |
| 15, A→c→B | 9745125 |
| 15, B→c→A | 2916837 |
| 16, returning pair | 21020783 |

All four overall minima occur at (A-mask,B-mask,cross-mask)=(112,84,1). The minimum with any fixed-site strong enlargement is 2916837, attained by the 15-site chart, and composite. The 14-site bank has prime quotients {2158693,2163467,3513421,3520009,3550843}; just the first two are below the enlargement threshold. Witness masks respectively (112,84,3) and (22,22,3). Trial division up to sqrt verifies the prime tests. Since the exhibited primes exceed 14, the automorphism group has order exactly 7 (order divides H and 14!). The result does not classify one-free-orbit witnesses.

## Replay (integers exactly represented: 16!<2^53)

```js
function counts(){
 const pop=x=>{let n=0;while(x){x&=x-1;n++}return n};
 const rot=x=>((x<<1)&127)|(x>>6);
 const necklaces=[];
 for(let s=1;s<127;s++)if(pop(s)<=3){let t=rot(s),ok=true;while(t!==s){if(t<s)ok=false;t=rot(t)}if(ok)necklaces.push(s)}
 const first=[112,22],seconds=Array.from({length:8},(_,m)=>[1,2,3].reduce((s,d)=>s|(1<<((m>>(d-1)&1)?7-d:d)),0));
 function graph(a,b,s,k){
  let n=14+(k===0?0:k===3?2:1),pred=new Uint32Array(n);
  const arc=(i,j)=>{pred[j]|=1<<i};
  for(let g=0;g<2;g++)for(let i=0;i<7;i++)for(let j=0;j<7;j++)if((g?b:a)&(1<<((j-i+7)%7)))arc(7*g+i,7*g+j);
  for(let i=0;i<7;i++)for(let j=0;j<7;j++)if(s&(1<<((j-i+7)%7)))arc(i,j+7);else arc(j+7,i);
  if(k===1||k===2)for(let i=0;i<7;i++){let a=k===1?i:i+7,b=k===1?i+7:i;arc(a,14);arc(14,b)}
  if(k===3){for(let i=0;i<14;i++){arc(i,14);arc(15,i)}arc(14,15)}
  return pred;
 }
 function H(pred){
  const n=pred.length,N=1<<n,D=new Float64Array(N*n);
  for(let s=1;s<N;s++)for(let a=s;a;a&=a-1){let v=31-Math.clz32(a&-a),t=s^(1<<v),h=t?0:1;for(let b=t&pred[v];b;b&=b-1)h+=D[t*n+31-Math.clz32(b&-b)];D[s*n+v]=h}
  let h=0;for(let v=0;v<n;v++)h+=D[(N-1)*n+v];
  if(!Number.isSafeInteger(h)||h%7)throw Error('invalid');return h/7;
 }
 let rows=[];for(let a of first)for(let b of seconds)for(let s of necklaces){let v=[0,1,2,3].map(k=>H(graph(a,b,s,k)));rows.push({a,b,s,d:pop(s),v})}
 return rows;
}
const rows=counts();
const min=k=>Math.min(...rows.map(r=>r.v[k]));
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true};
const mins=[0,1,2,3].map(min), byD=[1,2,3].map(d=>Math.min(...rows.filter(r=>r.d===d).map(r=>r.v[0])));
const primes=[...new Set(rows.map(r=>r.v[0]).filter(prime))].sort((a,b)=>a-b);
if(rows.length!==144||String(mins)!=="671191,9745125,2916837,21020783"||
String(byD)!=="671191,2142099,3491667"||String(primes)!=="2158693,2163467,3513421,3520009,3550843")throw Error("replay");
```

## Typed bridges and next test

The [pointed partial path orbit quotient](https://github.com/eliottcassidy2000/math/commit/6bbbfd0e9b276b5ad3a78f5d25cc86c31faa608f) supplies the missing quotient register; the [older cover/evaluation bank](https://github.com/eliottcassidy2000/math/blob/aaf3069d0395dcb4ecfa79110681db705ff2b68a/research/tournament-module-mod64-odd-cycle-parity-and-minimal-seven-witness.md) warns that aggregate path counts alone cannot price mixed incidence; and the [paired monodromy invariant pack formula](https://github.com/eliottcassidy2000/math/commit/34e64e25967a2d1898993c3570f3a566dd3cf881) explains why invariant-only mod-p computation is insufficient. The enlargement proof is a marked two-shore interface and positive path merge, not a claim that any arbitrary module has uniform incidence.

The next finite frontier is to augment only surviving mixed fixed-apex charts, using strong-growth one/two-vertex certificates, rather than enumerate general tournaments. The single-orbit compiler and unrestricted Chan–Pak remain open.

## Archive reconciliation and correction to the insertion-only read

This independent replay rediscovered an already stronger archived classification: [Dec 13 two-rotation window through 14,859,700](https://github.com/eliottcassidy2000/math/blob/6bbbfd0e9b276b5ad3a78f5d25cc86c31faa608f/research/chanpak_two_rotations_two_fixed_vertices_cutoff_20261213.md), which includes all five bare primes, three one-apex primes and the 16-site prime 9,960,169. Thus the result above is an independent replay and a half-sized chart normalization, not a new cutoff. The old [global first-prime threshold](https://github.com/eliottcassidy2000/math/blob/6bbbfd0e9b276b5ad3a78f5d25cc86c31faa608f/research/chan-pak-sevenfold-two-moving-orbits-global-threshold.md) reports a mixed-insertion minimum 2,695,086, which is a lower bound, not the complete apex count. The exact minimum 2,916,837 here agrees with the later full DP. The correction is conceptual: deleting the apex from its Hamiltonian word may break a directed adjacency. The insertion-only sum H(T)+Σ_P # transitions S→L (where c→S and L→c) counts precisely the words whose restriction remains a path. The remaining words have the unique form P c Q with P and Q a nonempty ordered disjoint path cover of T, ending at a∈L and starting at b∈S, with b→a. Thus the correction term is the positive named two-cover count

    E = Σ_{a∈L,b∈S,b→a} Σ_{A⊔B=V(T),a∈A,b∈B} End_A(a) Start_B(b).

The exact mixed-apex count is H+crossing sum+E. In particular any attempt to optimize full mixed extensions using only existing Hamilton paths discards the broken-deletion register. This explains the apparent discrepancy between the two archived minima and does not invalidate the older first-prime exclusion (the lower bound already suffices there).

For enlargements of a strong chart, [Session214 forced shuffle](https://github.com/eliottcassidy2000/math/blob/a89fb92bd5dc05b2d1bd8d96ae47a1144d1ee938/05-knowledge/results/session214_chan_pak_combined_proof_20261107/README.md) supplies H(new)≥(3H(old)+1)/2 for genuine growth. A future exact search should start from the existing 16-site bank, not from the weaker 14-site threshold. A larger 17-site frontier computation was started but not completed, so no extension of the archived 14,859,700 cutoff is claimed.
