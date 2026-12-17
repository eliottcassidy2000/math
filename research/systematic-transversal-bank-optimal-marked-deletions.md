# Optimal punctures of transversal readout banks

Extend [Shannon's three-local one-flag puncture](https://github.com/eliottcassidy2000/math/blob/6a3bca087f0fd678e4e1bcb8a61011f80b0cd12e/research/gilbreath-three-local-cyclic-composite-and-one-flag-deletion.md). Work with w shores of q named flags. Retain every direct read and append linear XOR checks of fan-in ≤w. The target is readout distance k+1, not prime-gap ascent.

## One deletion at arbitrary fan-in

Suppose a transversal w-uniform linear system is k-regular: each row has one flag per shore and no pair occurs in two rows. It has qk rows. On deleting one flag v, an optimal distance-(k+1) bank exists on the remaining m=wq−1 flags, with

    m + ceil(mk/w)

reads. Unlike simply dropping affected checks, the construction changes only the rows incident with v.

Write k=aw+b, 0≤b<w. Reserve any b of its incident rows, omitting v from them. In the other aw incident rows, list each surviving shore's aw endpoints and group them into a blocks of size w **inside that shore**. The endpoint lists have no repeats because each endpoint pairs with v at most once. Thus all remaining flags recover their incidence degrees. New same-shore pairs could not have occurred in any untouched transversal row; the b reserved mixed rows only retain pairs from their own old rows. So the result is still linear. The number of check rows is qk−k+(w−1)a+b=qk−a=ceil(mk/w).

For any t changed flags, XOR parity removes at most 2 binom(t,2) from the kt incidences, by linearity. Direct reads give total weight ≥t(k+2−t)≥k+1 for 1≤t≤k; larger supports use direct reads alone. Singleton input attains k+1 and proves the incidence lower bound against *every* systematic bank of fan-in ≤w, linear or not.

Concrete full range: if q is a prime power and w≤q+1, use w distinct slopes from the finite field together with infinity as needed (at most q finite slopes). The row parameters are i,t∈F_q: at finite slope a the coordinate is i+at, and at infinity it is t. If the degree k<q is wanted, take k values of t **only using finite slopes**, or instead use k parallel classes of a transversal design from the w finite slopes on w≤q. At w=q+1 the full k=q construction still works: the infinity shore uses degree q, and so do the finite shores. More generally for w≤q, direct products of finite-field constructions give every degree k≤q whenever every prime-power factor of q is ≥w: take k parameter tuples t, with finite-slope tuples componentwise distinct. Shannon's all-q w=3 construction covers more than this field/product existence condition.

## Multiple deletions inside one shore of a full design

Assume k=q and start with a full transversal design, so every pair across shores occurs exactly once. Delete any r flags in the same shore. Do not edit any surviving row. In each of the other w−1 shores every flag has lost exactly r incidences, while no surviving flag in the punctured shore has lost one. Thus if w|q and there is an r-regular w-uniform linear system on q points, add one copy inside each other shore. This reaches the global optimum on m=wq−r flags:

    number of mixed rows = q(q−r)
    number of internal rows = (w−1)qr/w
    total rows = mq/w.

Pair overlap across the two layers is zero. Existence of the internal system follows, for example, by splitting q=wQ into w shores of size Q when Q is a finite field size with Q≥w and r≤Q. No restrictions on the positions of the deleted flags are needed.

## Two and three deletions from the 24-flag three-local board

For q=8, w=3 divisibility fails, but the residue can be handled exactly, again leaving all surviving old rows unchanged. Use the full Latin-square design. For r=2 the two unaffected shores each need 16 incidences. Keep **one** crossed pair from any removed triple, then each unaffected shore has demand degrees 1 at the designated endpoint and 2 at the other seven. Five internal triples realize precisely this list: take K₅ and remove the edges of a disjoint three-vertex path and two-vertex edge, so the remaining graph has seven edges and degree sequence (2,3,3,3,3). Label its edges by the seven degree-two flags, place each edge-label at both ends, then put the remaining degree-one flag at the one degree-two vertex. The five vertex-label sets are the desired triples, and simplicity of the graph prevents repeated pairs. The reserved crossed pair was used only in the removed triple. Total extra checks: 48+11=59, so the exact systematic read budget is **81** on 22 flags, at distance nine.

For r=3, each unaffected shore needs a 3-regular linear triple system. The eight cyclic translates of {0,1,3} modulo eight work because its six directed differences are distinct. Total extra checks: 40+16=56, so the exact budget is **77** on 21 flags. These cover arbitrary choices of up to three same-shore deletions on the 24-flag board, adjoining Shannon's one-deletion budget 85. Deletions in distinct shores create different deficits and are not covered.

## Archive draws

- [Physical deficit seam](https://github.com/eliottcassidy2000/math/blob/6263f5d2c1e95c35f5657d1188fbbde613030a7b/research/gilbreath-prime2-physical-deficit-graphic-sum.md): keep named rows off the seam and put only the deficit into a new graph; at q=8, r=2 this is literal dual-graph incidence.
- [Marked Artin–Hasse grade intersection](https://github.com/eliottcassidy2000/math/blob/aa9a1284b2d25cf8019d0dc133cce0e9bf92e691/research/project03-artin-hasse-generic-smith-and-grade-clearing-defect.md): do not clear the aggregate degree first and discard the coordinate deficit. Here regrouping enforces each surviving flag's exact degree, not just the number of rows.
- [Layered chess history registers](https://github.com/eliottcassidy2000/math/blob/5fca627d9c041395e556b54e697d099070eae4af/research/chess-two-knight-layered-repetition-registers.md): a physical tag separates otherwise overlapping interactions. Here the same-shore/cross-shore tag prevents old and new checks from sharing any pair; this says nothing about chess positions.
