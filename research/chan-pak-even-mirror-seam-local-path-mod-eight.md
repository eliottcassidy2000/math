# An even-path test for the full mod-eight bit of a reversed mirror seam

Let T be an even-order tournament with an involutive anti-automorphism α. For a matched pair v,w=α(v), write E(v,w) for the number of simple directed paths from v to w of positive even length in T with the seam arc deleted. Let T' reverse that one seam. Then
```
H(T')−H(T) ≡ 2(E(v,w)+E(w,v)) (mod 8).
```
Both path counts are even. The test needs only two endpoint-specific subset DPs modulo four. In particular this is a test of the full Hamilton count, not the folded count.

**Proof.** In the [Grinberg–Stanley odd-cycle expansion](https://arxiv.org/html/2307.05569#S7), each unordered collection of k disjoint directed odd cycles contributes 2^k, with unused vertices left as singleton cycles. A mirror takes a cycle to its reversed α-image. It fixes no odd cycle individually, since the vertex set of a fixed odd cycle would be an odd invariant subset of a fixed-point-free involution. Thus the one-cycle contribution is 4 per mirror orbit. Modulo eight the two-cycle term is 4 per mirror-invariant collection, namely one for each mutually disjoint pair of mirrored cycles; all other two-cycle collections cancel in pairs. This gives 1+4I for H(T), with I the number of intersecting mirror pairs of odd cycles, as in the [concurrent mod-eight derivation](https://github.com/eliottcassidy2000/math/blob/1b41287a469c12c0c6d7a758ea6ec89ca09f7252/research/hardy-chan-pak-even-self-converse-mod-eight-cycle-intersection.md).

Any old or new odd cycle that uses the seam belongs to an intersecting pair: the mirror preserves the oriented seam and both ends are in both cycles. The old cycles through the seam are in bijection with even return paths in one direction, the new cycles with those in the other. Each pair comprises exactly two such cycles, so I changes by half the difference in even-path counts. The sign in the displayed formula can be plus since each count is even (paths pair by mirror and reversal, with no fixed odd-cardinality vertex set). All cycles without the seam, and their partners, are unchanged.

The same orbit bookkeeping yields a **mod-sixteen inventory** on the original board. If D counts disjoint mirror pairs of odd cycles and P counts size-two mirror orbits of unordered two-cycle packings, then
```
H(T) ≡ 1+4I+8(D+P) (mod 16).
```
The one-cycle term is 4(I+D), the two-cycle term is 4D+8P, and the three-cycle contribution vanishes modulo sixteen since a 3-element packing cannot be invariant without a fixed odd cycle.

**Seven-pair check.** In the [Paley two-shore witness](https://github.com/eliottcassidy2000/math/blob/13e7c819cbbae4cfce5ab1195125de79c885e67d/research/euler-chan-pak-two-orbit-self-converse-path-orbits.md), label pairs by their first-shore label 0 through 6. The forward/reverse E residues modulo four are (0,2), (2,0), (2,2), (0,2), (0,2), (0,0), (0,2). Consequently exactly seams 0,1,3,4,6 flip the full mod-eight bit; the no-switch full count is 15,144,269 and every predicted residue matches a separate full subset DP. This keeps the bit on pairs 2 and 5. It sharpens the earlier observation separating [literal mirror and full seam probes](https://github.com/eliottcassidy2000/abstract-structures/blob/091b353e4f5dafc82a94cdc12262d8ae75b89628/abstract-concepts/mirror-seam-affine-path-probes-and-backward-suffix.md). It does not resolve Chan–Pak coverage.

```js
console.log((function(){const n=7,N=14,F=1<<N,M=3;const arc=(i,j)=>{if(i===j)return false;const x=+(i>=n), y=+(j>=n),d=(j%7-i%7+7)%7;if(x===y)return [1,2,4].includes(d);return x?!((M>>((7-d)%7))&1):!!((M>>d)&1);};
function even(a,b){const p=new Uint32Array(F*N);p[(1<<a)*N+a]=1;let z=0;for(let s=1;s<F;s++){if(!(s>>a&1))continue;if(s>>b&1){let v=s,k=0;for(;v;v&=v-1)k++;if(k&1)z=(z+p[s*N+b])%4;continue;}for(let i=0;i<N;i++){const h=p[s*N+i];if(h)for(let j=0;j<N;j++)if(!(s>>j&1)&&arc(i,j))p[(s|1<<j)*N+j]=(p[(s|1<<j)*N+j]+h)%4;}}return z;}
return Array.from({length:n},(_,a)=>{const b=n+(7-a)%7;return [even(a,b),even(b,a)];});})());
```
