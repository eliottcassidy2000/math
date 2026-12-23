# DRT centroids flatten already past one third, with an exact order15 exception

Ordered session 150/223; pinned crypto-notes manifest directory 000109 (manifest only). Independent tournament harmonic result improving the earlier half-centroid bound 104 by combining it with 101's regular cutoff.

Let T be DRT n=4t+3, r=(n-1)/2. Every inneighborhood is an internally regular tournament. For every j>=ceil((n+2)/3), n>=19, the graded top-SCC centroid is exactly uniform.

## Proof
A nonstrong j-subset with neither source nor sink has a one-way cut A→B with both a,b>=2 (leading SCC versus remaining part; no source/sink). If a=2 or b=2, the other size is at most t by the common-out/inneighbor law, so j<=t+2=(n+5)/4. If a,b>=3, the DRT cut inequality ab<=n-j gives 3(j-3)<=n-j, so j<=(n+9)/4. At n>19 both bounds are strictly below (n+2)/3. At n=19, the second bound permits j=7 only with sizes3,4 and exact equality ab=k; impossible since equality requires both shores odd (104). The first bound is also below7. Thus every nonstrong subset in the stated range has a source or sink.

All source-subset corrections cancel globally by 102. For sink v, every j-subset having v as sink is {v}∪R with R a (j-1)-subset of I_v. The top-SCC centroid within this regular r-vertex inneighborhood at j-1 is uniform by 101, because j-1>=2r/3. Hence at every vertex u the actual total mass from all sink-containing j-subsets is r*[C(r,j-1)/r]=C(r,j-1), since u belongs to the inneighborhoods of exactly r sinks. The uniform baseline also gives C(r,j-1): u is sink itself C(r,j-1) times, and nonsink member r C(r-1,j-2) times, divided by j.

There is no double counting of source-and-sink subsets in this range: between source v and sink w, the remaining vertices must be beaten by v and beat w, a set of exactly t in a DRT, so j<=t+2, already below threshold. All other subsets strong, zero correction. This proves the theorem.

## Exact n15 exceptional shell
At n15, j6, the preceding mixed cut permits 3→3 tight cuts; 2→4 impossible by t=3. Source and sink corrections still cancel (j-1=5>2r/3, overlap impossible). The remaining nonsource/nonsink sets are exactly tight 3→3 pairs, each shore a regular triangle, giving correction +1/6 per top vertex, -1/6 per bottom vertex. In the dyadically doubled DRT15, 107 proves exactly seven oriented 3→3 cuts all with distinguished o in A and never B. Its sixth SCC centroid therefore exceeds uniform by precisely 7/6 at o. This witnesses the genuine exception at the borderline n15 and connects the equality cuts to an actual harmonic observable.

Three historical roots: the regular 2/3 cutoff and Paley half-cut rotation, 3→5/ternary Moore symmetry, and nine-clock / Gilbreath named divergence versus uniform aggregate. High-order uniformity of DRTs is now a general structural theorem, but does not erase every near-boundary cut or imply vertex transitivity.
