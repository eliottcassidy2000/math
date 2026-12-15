# All 39 minimum three-port hinge banks need three added reads for one erasure

**Exact for additive augmentation on the released mod-25 fixture.** Keep the nine original raw scalars at their named phase ports, fix every new raw scalar in advance, then recombine only within each port once the separation is known. No deletion or replacement of the old reads is permitted. Every one of the [39 minimum three-phase banks](https://github.com/eliottcassidy2000/math/blob/a417c1a1697d1a908e5786795f6c9791d65dc436/research/project11_hinge_nine_raw_reads_three_phase_classification.md), with any choice of basis in each stored space, can tolerate one erased scalar after adding **exactly three** reads. In particular, no one- or two-read augmentation suffices. This is not a global lower bound on redesigned banks with more than three ports.

## Lower bound

At separation t, let N be the two-dimensional native membership-normal plane of an old port and M its three-dimensional stored span. A transverse direction is a member of M∩N not lying on the common normal. The original bank needs transverse directions from three phases to detect inconsistency; even reading two full membership planes and common normals on the other phases leaves a compatible point.

If the port receives no extra reads, it can retain a transverse direction through *every* one-read erasure only if M contains the entire N. Indeed, if M∩N is a line, that line cannot lie in all three of the basis-deletion planes: their intersection is zero. An old three-dimensional port can contain at most one full N, since at a fixed port normal planes for distinct separations have zero intersection, so two would span dimension four.

- With no new port, some old port has no extra reads if at most two are added. It cannot withstand deletion for four separations.
- If the additions land on two distinct new ports, or one reaches a new port and one an old port, each new one-read port handles at most one separation. An untouched old port must withstand erasure for at least two uncovered separations. That is impossible.
- The only remaining possibility is both reads on one new port. Its two-dimensional stored span gives transverse coverage for at most three separations by the [native plane census](https://github.com/eliottcassidy2000/math/blob/a417c1a1697d1a908e5786795f6c9791d65dc436/research/project11_hinge_nine_raw_reads_three_phase_classification.md). For an uncovered separation every old port would have to contain the full corresponding N. But both allowable old triples contain phase **1**, and none of its 27 candidate three-spaces contains a full native normal plane for *any* separation. The replay checks this directly by rank. Across the 39 actual banks the only full-plane events are in phase 4 at separation 3, on four banks, so no other triple evades the phase-1 obstruction.

The erased read in the lower bounds is at an old port and may depend on the proposed bank and separation. Since the final verdict has to work for all erasures, this is a valid adversary. A common-only equation at the new port does not help: the two intact old membership planes already agree on that normal.

## Sharp construction

At each old port append the sum of its three basis covectors. If that new read is erased the old basis remains; if an original is erased, subtract the other two original replies from the sum. Every surviving transcript recovers all nine old scalar values, and the old decoder applies unchanged. The added read is distinct from each original basis direction. The twelve-read bank therefore tolerates one erasure on the original support.

## Short replay extension

In the [three-phase classification replay](https://github.com/eliottcassidy2000/math/blob/a417c1a1697d1a908e5786795f6c9791d65dc436/research/project11_hinge_nine_raw_reads_three_phase_classification.md), append this before its final block brace. The native normals are stored projectively, so a full two-dimensional normal plane over F5 contains six entries.
```js
if (Men[1].length !== 27 ||
    Men[1].some(X => [1,2,3,4].some(t => X.t[t].length === 6))) {
  throw Error("phase 1 unexpectedly contains a full normal plane");
}
let it = 0, full = 0;
for (const [i,j,k] of [[0,1,2],[1,3,4]])
  for (const A of Men[i]) for (const B of Men[j]) for (const C of Men[k]) {
    if (![1,2,3,4].every(t => hits(A.t[t], B.t[t], C.t[t]))) continue;
    it++;
    for (const [p, V] of [[i,A],[j,B],[k,C]])
      for (const t of [1,2,3,4])
        if (V.t[t].length === 6) {
          if (p !== 4 || t !== 3) throw Error("unexpected full native normal");
          full++;
        }
  }
if (it !== 39 || full !== 4) throw Error("wrong augmentation census");
```

Compare [one-lie fresh typed reads](https://github.com/eliottcassidy2000/math/blob/1d6e758a962c76124b2ade385f328c4571c08d5f/research/project11_hinge_fresh_adaptive_one_lie_exact_and_fixed_frontier_20261215.md): that problem chooses a query with the separation already named. Here the raw storage must work before the separation is revealed. Neither statement identifies a terminal Witt witness.
