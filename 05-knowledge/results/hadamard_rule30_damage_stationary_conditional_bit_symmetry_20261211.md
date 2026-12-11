# A fair bit hidden inside the stationary Rule 30 damage front

Use the [all-width synchronization theorem](https://github.com/eliottcassidy2000/math/commit/89bfabe32b5889cb8c1b9147c6f890ab52a1538f) to take the stationary driven limit. Number positions from 0 at the extreme edge. The first three discrepancy bits are 101. **Conditional on zero discrepancy at position 4, position 3 is a fair bit independent of all other discrepancy positions.** This condition has probability 2/3, at every width that contains those positions.

Let c,d,e and C,D,E be positions 2,3,4 in the two rows. In stationarity the position-1 bits are both 1 and C=1−c. Thus the update is
     
    d^+=1−(c OR d),         e^+=c XOR (d OR e),
    D^+=1−(C OR D),         E^+=C XOR (D OR E).

The following set is closed: d,D never both equal one; if both zero, e=E=1; if d=1,D=0 then E=0; symmetrically if D=1,d=0 then e=0. Verify directly: from both-zero the row with c=0 gets d^+=1 while the other row gets e^+=0. If d=1,D=0 and c=0, the new d's are both zero and the e's are both one; if c=1, they are respectively (0,1) and (0,0). The other case is its mirror. This nonempty closed set supports the unique stationary law.

It follows that the position-4 discrepancy at time t is one exactly when the position-3 discrepancy at time t−1 is zero. The latter has transitions 0->1 always, and 1->0 or 1 with probability 1/2, hence stationary probability 2/3 of being one. When position 4 at the new tick is zero, there was exactly one nonzero d in the preceding pair. Flip the fresh fair driver bit that supplies c and C at the preceding tick. It flips the new position-3 discrepancy and toggles both e bits, keeping their discrepancy unchanged. All positions >=5 at the new tick use only positions >=3 from the previous row; those previous values did not depend on this fresh driver. Positions 0,1,2 retain their fixed differences. Thus this measure-preserving involution flips only the specified discrepancy bit, at every finite width, and therefore in the consistent stationary limit as well.

Exact Markov computation gives 60 recurrent paired states and ten seven-bit shapes (integer total weight 72), then 150 paired states and eighteen eight-bit shapes (integer total weight 1800). The invariant is not inferred from those finite widths.
