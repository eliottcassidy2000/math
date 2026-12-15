# Named Newton depths at native rank using ramified slope tags

The [multiplicity-only price for recovering every factor name](https://github.com/eliottcassidy2000/absolute-shtuka/commit/ad24ee15bf18afef76d72d8be1b3be53782cc154) is exponential at equal degree: it encodes names in subset sums of operator ranks. If the comparison may be ramified and the factors can be rescaled before reading, there is a different exact trade: *keep the original operator rank, put the names in slope residues, and pay ramification instead*.

## Integer depths

Let S be a complete DVR with uniformizer π. Let A_i be the named unramified comparison factors, of arbitrary degrees d_i, and x_i their input elements. Take a comparison extension with uniformizer ω satisfying ω^E=π (an Eisenstein extension), where E≥g and g is the number of factors. On the base-changed i-th factor multiply by ω^(i−1)x_i instead of x_i. The characteristic polynomial of the direct sum still has degree Σd_i; no factor is replicated. The Newton slopes in the new uniformizer are
```
E v_i + i−1, repeated d_i times.
```
Each finite slope labels its factor by its residue modulo E. The quotient after subtracting that residue is the original depth v_i. To recover depths clipped at N, retain only slopes at most EN−1 and use depth N at every missing label. This also handles zero components. For example on S×S×A₂ the former ambiguous inputs (1,1,π) and (π,π,1) have slope lists (0,1,5,5) and (2,2,3,4) when E=3. The native operator rank is four in both.

The sparse direct coefficient budget can be made explicit. Only horizontal indices j that are subset sums of d_i can be vertices; read c_j modulo ω^(j(EN−1)+1) at those indices. A coefficient known only as zero modulo its threshold is above the relevant Newton hull and can be dropped. This suffices, not a coefficient-optimality claim for this new model.

**Sharp ramification for additive tags at equal rank.** Suppose the factors all have the same degree, g≥2, and the allowed preprocessing is multiplication by a prescribed ω^(a_i) in each factor with a_i nonnegative. If E<g, two tag exponents have the same residue, say a_i≤a_j. On those two slots assign depths (a_j−a_i)/E and N, respectively, so their slopes are a_j and a_j+EN. Exchange those two slopes by assigning depths (a_j−a_i)/E+N and 0. These are nonnegative integral depths, the entire characteristic polynomial agrees (take scalar powers of π), yet the clipped depth of the j-th labelled factor changes from N to zero. Distinct residues are therefore necessary; E=g is optimal in this multiplicative tag model, with tame E optionally chosen larger to avoid the residue characteristic.

## Common denominator of fractional depths

If the original normalized depths lie in (1/ℓ)Z, choose E=ℓM with M≥g. The finite slopes E v_i+i−1 now have the label modulo M. The same cutoff at EN−1 reads everything below N because the last possible original depth is N−1/ℓ. If a named comparison factor itself splits on this extension, all roots arising from that original slot still have the same labeled value and can be counted together. The construction needs access to the original named comparison factors before taking the characteristic polynomial; it cannot unscramble an already-forgotten product. It preserves a depth profile, not the whole original functor of points.

This complements the [modular count register](https://github.com/eliottcassidy2000/absolute-shtuka/commit/f402c9a4ea9e8130b256221fd82e97968ec19c28): that read alters multiplicities, this one alters slopes before forgetting the phase. The atlas [ramified seam Smith costs](https://github.com/eliottcassidy2000/abstract-structures/commit/7fef6da87c0447bf2f8e1d83c6d278f93ff4fc7e) help keep the costs in their original units. This is a local comparison option, not a Lean rebuild or an absolute-shtuka construction.
