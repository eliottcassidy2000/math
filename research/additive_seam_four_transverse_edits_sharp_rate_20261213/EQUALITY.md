# Equality banks and the fifth-edit obstruction

The [sharp coefficient proof](README.md) gives more than a construction. If a fixed transverse bank on balanced phases has exactly 48q/25 probes and detects four edits, its structure is forced. This complements [Fermat's parallel 800-row construction and leading bound](https://github.com/eliottcassidy2000/math/blob/0827ed3508277a8df601cef4238a5b669b77b66/research/fermat_four_transverse_edits_girth_probe_coefficient_20261213.md).

In the notation of the lower bound, equality forces T=0 and equality in the incidence bounds, so
$$
 |L|=4q/25,\qquad |A|=12q/25,\qquad |B|=9q/25.
$$
Every low row has three A neighbors; every A row has one low neighbor and three B neighbors; every B row has four A neighbors. In particular there cannot be an equality bank unless 25 divides q. This conclusion does not use the construction's chosen voltages.

The degree-four direction lists at **all** A and B vertices must be full circuits. Indeed if an A–B edge were outside the circuit at B, it would hide two edits if also outside at A, or three along L–A–B otherwise. With B now having a full circuit, suppose some A–B edge were outside it at A. At B switch this edge and any second A′ neighbor edge. If the second edge is outside the circuit at A′, the two singleton endpoints cancel B. Otherwise also switch A′'s circuit edge to its low neighbor, producing a four-edit cancellation. So every A–B edge is in the circuit at A as well, and its low edge was already forced to be in that circuit.

Every four-cycle would yield four invisible row edits: switch exactly the two cycle incidences at each vertex of the cycle, permitted either by a circuit star or by a basis star. Hence an equality bank necessarily has girth at least six. Conversely the displayed class and circuit conditions plus girth at least six are sufficient, by the leaf argument in the main proof. This characterizes equality in terms of the probe graph and its local directions, not just up to a count.

**No equality bank detects five edits.** Choose a B row and two of its A neighbors. Their L neighbors must differ; otherwise these four rows form a four-cycle. The five distinct rows on the path L–A–B–A′–L′ support an invisible pattern: switch the singleton at each low end and switch exactly the two path edges at each degree-four row. Thus the obstruction first appears at exactly five rows for every equality bank. This is a strict impossibility at exact density on every fixed board, not an asymptotic lower bound separated by a positive coefficient for five-edit detection.

For the cyclic construction in the main proof one may also sharpen the additive remainder. Take the entire number of 25-row type batches if the per-phase remainder r is zero or r does not belong to {1,2,3,4,6,9}. The K_(4,4) remainder lift has no four-cycle for every such positive r, since those are exactly the positive divisors of possible nonzero voltage products. Otherwise borrow one 25-per-phase batch. The leftover has at most 34 rows per phase; the total uses at most 48q/25+544/25 probes for all sufficiently large balanced q. This gives a bounded rounding loss, not an exact dyadic rounded formula.
