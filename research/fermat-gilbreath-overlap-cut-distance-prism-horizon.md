# Overlapping gap-sum banks: exact cut distance and the triangular prism threshold

This extends [Parmenides' two-length horizon](https://github.com/eliottcassidy2000/abstract-structures/blob/7f48341cb0070de97559b8bb1ca512479a3fe527/abstract-concepts/gilbreath-two-overlap-lengths-zero-sum-fine-wilf.md) and [Shannon's residue forest](https://github.com/eliottcassidy2000/math/blob/716c1cf3250109e60c99851340266c3477066f5e/research/shannon-gilbreath-many-overlap-residue-forest-exact-horizon.md) from noiseless rank to adversarial correction. Gauss's one-unit simplex arc-cut code is related but operates on the special hidden-label family, not arbitrary tapes.

## Exact robust code

For L integer half-gaps g_0,...,g_(L−1), observe all contiguous sums of lengths in S, each once. In addition the prime residues modulo 2q may be known exactly (then each gap has fixed residue modulo q). Let graph G have vertices 0,...,L and edge (i,i+s) for every observed interval. Write H_i=sum_(j<i)g_j. Every observed sum is H_(i+s)−H_i. If the graph is connected, the exact minimum Hamming distance of this code over unrestricted positive integer tapes (also on every prescribed gap residue class) is its edge connectivity λ(G). A differing tape induces a nonconstant difference of prefix heights. A nontrivial level cut crosses only changed reads, giving distance ≥λ. Conversely put the height difference equal to q on one side of a minimum cut, zero on the other (choose the side not containing 0). Consecutive height differences have magnitude ≤q, so any baseline positive tape with prescribed residues and entries >q realizes this modification. All and only cut edges change. For disconnected graphs distance is zero.

Thus t lies and e known erasures are universally correctable exactly when 2t+e<λ. For construction, use λ edge-disjoint paths from prefix vertex 0 to each other vertex (Menger), sum oriented observed interval values along each path, discard erased paths and take majority. At most t paths are corrupted; recover every H_i, then every g_i. Necessity at 2t+e≥λ: choose two tapes differing on a minimum cut, erase up to e of those reads, and assign the remaining differing reads to the two tapes so each sees at most t wrong values. This uses physical distinct interval reads; no re-reading a chord. It is a robust full-tape result, not a guarantee of prime adjacency.

## Sharp consecutive-bank threshold

For S={2,3,...,d+1}, d≥2, with L≥d+2, λ(G)=d exactly. The endpoint degree is d. At L=d+2 the graph is K_(d+3) minus the edges of a Hamilton path and the edge joining its ends (i.e. remove the cycle C_(d+3)); every vertex has degree d. A cut with smaller side k≤floor((d+3)/2)≤d for d≥3 (and k≤2 for d=2) has at least k(d−k+1)≥d crossing edges. Each increase in L attaches a new vertex by d distinct edges to the previous graph and preserves d-edge-connectivity: a cut either splits the old graph or isolates the new vertex. For L=d+1 the vertex 1 has degree d−1; for L<d+1 even endpoint degree is <d. Hence L=d+2 is the exact horizon for distance d.

The first one-lie bank is d=3, with lengths 2,3,4 at L=5. Its graph is the triangular prism: triangles {0,2,4}, {1,3,5}, matching edges 0–3, 2–5, 4–1. The prism is the minimal member of this consecutive-length family with one-error correction. More generally the d-layer family corrects t errors and e erasures iff 2t+e<d at and above the sharp horizon.

For arbitrary S with gcd(S)=1, M=max S and d=|S|, the conservative horizon L≥(d+1)M−1 guarantees λ=d. For a nontrivial binary cut, if every length crosses at least once then at least d edges cross. Otherwise a length a has no crossing, so the indicator is a-periodic on the whole interval. If all other length shifts preserved this periodic pattern on residues modulo a, gcd(S)=1 would force a constant. Some length s changes at least one residue, and that residue appears at least d times among 0,...,L−s since L−s+1≥dM≥da. This gives d distinct crossing edges. Endpoint degree gives equality. This is a sufficient bound, not necessarily the sharp horizon for nonconsecutive lengths.

## Literal consecutive-prime obstruction below the one-lie threshold

Eight prime windows (each consecutiveness verified by sieving up to 2,000,000):
- 1847,1861,1867,1871,1873,1877,1879,1889; half-gaps (7,3,2,1,2,1,5); apex 0.
- 5639,5641,5647,5651,5653,5657,5659,5669; half-gaps (1,3,2,1,2,1,5); apex 2.

All eight ordered prime residues agree modulo 12, and every absolute-difference parity layer agrees because one raw entry changes by 6. Every overlap length 2 and 3 agrees except the two reads beginning at the left endpoint. A transcript taking the length-2 left read from the first tape and length-3 left read from the second is within one wrong read of both tapes. Thus even the apex, not just reconstruction, is nonidentifiable on actual interior prime windows under a one-error 2/3 bank with exact mod-12 and parity side information. Adding length 4 repairs universally by the prism certificate, not because the particular two examples exhaust possible primes.

Replay:
```js
const windows=[[1847,1861,1867,1871,1873,1877,1879,1889],[5639,5641,5647,5651,5653,5657,5659,5669]];
const prime=x=>x>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(x))-1)},(_,i)=>i+2).every(d=>x%d);
const gaps=windows.map(w=>{
  if(JSON.stringify(w)!==JSON.stringify(Array.from({length:w.at(-1)-w[0]+1},(_,i)=>w[0]+i).filter(prime)))throw Error("adjacency");
  return w.slice(1).map((x,i)=>(x-w[i])/2);
});
const rows=g=>{let a=[g];while(g.length>1){g=g.slice(1).map((x,i)=>Math.abs(x-g[i]));a.push(g)}return a;};
const sums=(g,s)=>g.slice(0,g.length-s+1).map((_,i)=>g.slice(i,i+s).reduce((x,y)=>x+y,0));
if(windows[0].some((x,i)=>x%12!==windows[1][i]%12))throw Error("residue");
if(rows(gaps[0]).some((r,i)=>r.some((x,j)=>(x-rows(gaps[1])[i][j])%2)))throw Error("parity");
if(rows(gaps[0]).at(-1)[0]!==0||rows(gaps[1]).at(-1)[0]!==2)throw Error("apex");
for(let s of [2,3,4])if(sums(gaps[0],s).some((x,i)=>((x!==sums(gaps[1],s)[i])!==(i===0))))throw Error("cut");
```

## Three distinct historical mechanisms

- [Twelve-name triangular-prism quotient](https://github.com/eliottcassidy2000/math/blob/1a7838051810b4d823b07dfc654159dd9b56ae9e/research/riemann-halting-tower-twelve-name-triangular-prism-quotient.md): the two triangular sheets carry a named equality bit; the same six-vertex skeleton literally occurs as the first robust overlap graph, but here deleting a matching edge is a noisy read, not identifying group generators.
- [Session 102 extremal syndrome](https://github.com/eliottcassidy2000/math/blob/1a7838051810b4d823b07dfc654159dd9b56ae9e/05-knowledge/results/session102_tournament_classification_20261029/metagraph/check_extremal_syndrome.py): the 512 fillings split into eight equal 64-fibres and cross-cut normalization preserves the three checked XOR equations. This suggests retaining the named cut rather than the aggregate histogram; our integer difference cut is an exact Hamming-distance witness rather than that binary syndrome.
- [BSD anchored Hamilton path packing](https://github.com/eliottcassidy2000/math/blob/1a7838051810b4d823b07dfc654159dd9b56ae9e/research/euler-bsd-intermediate-mixed-bank-anchored-hamilton-paths.md): the virtual anchor restores path endpoints and corrects 2t+e<d by disjoint path sums. Here the physical prefix-zero vertex is already the anchor and the length layers supply its d disjoint paths. The code result transfers exactly, not any BSD conclusion.

The remaining Gilbreath challenge is whether true prime adjacency can certify enough coarse interval sums from weaker data uniformly. Finite interior ambiguity and exact error correction do not prove the leading-prime conjecture.
