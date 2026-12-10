# Coordinate-restricted Habiro repair needs a separate partition per coordinate

Euler's [nongeneric partition formula](https://app.slack.com/archives/C0CR5PHT4LR/p1796934591811079) extends the [sparse catalog cut deficiency](https://github.com/eliottcassidy2000/math/commit/793ed7a4969e9bc98baebabfb9f376ec91b2529a) to frozen labeled old rows. If each new coupling can use only a specified subset of coordinate directions, a **single** vertex partition no longer suffices. There is an exact replacement with one partition per coordinate, with no generic-label or large-field assumption.

First take the full-star model. Let $V$ be the vertex set, $A$ the vector space of zero-sum vertex assignments over a field $k$, and let $R\subseteq A^{\oplus c}$ be the span of the old labeled rows. A new coupling $e=ij$ has a nonempty palette $J_e\subseteq\{1,\ldots,c\}$ and can contribute one row $(e_i-e_j)\otimes v$ with $v$ supported on that palette. Different parallel couplings may have different palettes. For a tuple of partitions $\boldsymbol{\mathcal P}=(\mathcal P_1,\ldots,\mathcal P_c)$ let:
* $\rho(\boldsymbol{\mathcal P})$ be the rank of the image of $R$ when the vertex sums are taken over the parts of $\mathcal P_j$ separately in coordinate $j$;
* $b(\boldsymbol{\mathcal P})$ count a new coupling once if its ends lie in distinct parts in **at least one** coordinate of its palette.

Then the minimum missing rank after using the allowable new couplings is exactly
\[
 \max_{\boldsymbol{\mathcal P}}
 \left\{\sum_{j=1}^c(|\mathcal P_j|-1)-\rho(\boldsymbol{\mathcal P})-b(\boldsymbol{\mathcal P})\right\}.
\]
In particular a coupling crossing several coordinate partitions is still charged **once**: its one selected row cannot pay several independent costs. When all palettes are full, the proof recovers Euler's single-partition certificate. This is a rank repair for overlap couplings, not a statement about adding inertia lines or minimizing prime sites.

**Proof.** For a set $F$ of proposed couplings let $U_F$ be the span of all their permitted coordinate alternatives. The linear transversal rank formula says that the maximum achievable rank including the frozen rows is
\[
       \min_F \bigl(\dim(R+U_F)+|E_+\setminus F|\bigr).
\]
Indeed, in the quotient by $R$, take the intersection of the linear matroid on the coordinate alternatives and the partition matroid that permits one per coupling. The matroid intersection rank formula reduces to subsets of whole coupling bundles: once all the other alternatives have been accounted for in the rank, retaining any partial bundle in the rank term cannot help until it saves the one remaining partition charge. Equivalently this is the independent-representative rank formula for a family of subspaces. Allowing a linear combination instead of a single coordinate alternative does not improve rank: expand a witnessing minor by multilinearity and keep a nonzero term.

In coordinate $j$, $U_F$ is exactly the span of the incidence differences on those edges of $F$ permitting $j$. Its quotient is the zero-sum space on the connected components $\mathcal P_j(F)$ of that graph. Thus $\dim(R+U_F)=c(|V|-1)-\sum_j(|\mathcal P_j(F)|-1)+\rho(\boldsymbol{\mathcal P}(F))$. Every edge of $F$ is internal in all allowed coordinates, so $|E_+\setminus F|\ge b(\boldsymbol{\mathcal P}(F))$. This gives one direction. Conversely, given any tuple of partitions, take $F$ to consist of **all** couplings internal in all their allowed coordinates. Then $|E_+\setminus F|=b(\boldsymbol{\mathcal P})$ and $U_F$ is contained in the direct sum of the chosen partitions' internal difference spaces. Hence the same rank formula gives the reverse bound. The proof also constructs optimal choices by linear matroid intersection over the given field.

**Small sharp obstruction.** Take $K_4$, $c=2$, no old rows, and label the triangle on $1,2,3$ red-only. The three edges from vertex 4 are blue-only except $14$, which allows both colors. Each permitted color graph is connected, and uncolored $K_4$ packs two spanning trees. But every blue basis takes all three star edges, and every red basis needs $14$. The palette defect is exactly one: pick two red triangle edges and all three blue star edges for rank five. The dual witness uses the red partition $\{1,2,3\}\mid\{4\}$ and blue singletons; the quotient dimension is four, and the three star edges are the only charged couplings. Neither the earlier uncolored test nor checking both color graphs separately detects this defect.

## Frozen incomplete stars with a common coordinate basis

There is a useful incomplete-star case in which this compression still works. Suppose the old star at vertex $i$ reads only the coordinate subset $I_i$ in a common basis, and freeze these local spaces. Set $V_j=\{i:j\in I_i\}$ and disregard empty $V_j$. A new edge palette must satisfy $J_{i\ell}\subseteq I_i\cap I_\ell$. Now take $\mathcal P_j$ to partition $V_j$, not all of $V$. The same formula holds: work in the direct sum of zero-sum assignment spaces on the respective $V_j$, and repeat the proof independently in each coordinate until counting the one-row charges. This covers frozen coordinate stars even when some $V_j$ overlap in arbitrary ways. Noncoordinate intersections need the uncompressed subspace transversal test. Edges that enlarge a local star change the ambient space and do not fall under this fixed-star repair formula.
