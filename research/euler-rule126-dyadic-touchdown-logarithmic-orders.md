# Rule 126: the difference between the two boundary amplitudes has logarithmic contacts

The [strict phase comparison](https://github.com/eliottcassidy2000/math/blob/eca0539da2fca9b26410e2ace0083ed68db25610/research/rule126-inner-outer-collar-amplitudes-strict-phase-order.md) writes
`H(1/8+t/32)−ρH(1/2−t/32)=ρ^(−5) F(t)` for 0≤t≤1, where F is the cumulative signed mass of the terminal D=Πr+ρl with Perron normalization W. Although the two original H openings have no logarithm in their scale law, **the contacts of F with zero do**. Put s=√17. For every integer j≥3,

    F(1/2+2^(−j)) = ρ^(−j)[(9+s)j−11−s],
    F(1−2^(−j))   = ρ^(−j)[(1+s)j+1−s].

For j≥4 one also has

    F(1/2−2^(−j)) = ρ^(−j)[(1+s)j−2s].

In particular the ratios of the two leading coefficients on the right and left of 1/2 are (9+s)/(1+s)=ρ−1. The [reflected drift comparison](https://github.com/eliottcassidy2000/math/blob/9fa5c718af83020a1a42c0fdc0959b5766843bd7/research/rule126-uniform-two-sided-touchdown-mantissa.md) extends that ratio to arbitrary increments, with error O(1/log(1/h)). At arbitrary sufficiently small h>0, both one-sided departures from each interior dyadic touchpoint t=2^(−m) are Θ(h^η log(1/h)), η=log₂ρ (the implicit constants may depend on the symmetry scale, or can be made uniform when h/t→0 with log(t/h) instead).

Proof: the first signed mass is the cylinder starting with 1 then j−1 zeros; the second is minus the all-ones cylinder, since the total signed mass is zero. In the case j=3 evaluate the terminal in each cylinder and its one-digit increment with the Perron row. This gives 16+2s and −4−2s respectively, and increments 9+s and −1−s respectively. The increment is fixed by the appended constant digit, so induction gives the formulas. The third formula follows from F(t/2)=F(t)/ρ. On the right of 1/2 the restriction near that point is a positive measure (the bin 100 in the strict phase proof), so arbitrary h is bounded by its two adjacent dyadic values. From the left of 1 one may either use the suffix bounds of that proof, or derive the same two-sided estimate by a leading-measure argument: the all-ones bin terminal is its depth-3 terminal plus (j−3) times a fixed nonpositive increment with strictly negative Perron mass. Any subset of that bin has positive mass bounded by a fixed constant times ρ^(−j), by the positive part of the depth-3 terminal. For 2^(−j−1)<h≤2^(−j) the tail contains the full next dyadic bin, whose negative mass has magnitude Θ(jρ^(−j)); the positive remainder is O(ρ^(−j)). An upper bound follows from the absolute mass of the larger bin. Scaling by powers of two takes the two estimates to the intermediate contact points. This uses the fixed public Rule 126 model only.

For replay, use the strict phase note's exact check and insert before its closing brace:
~~~js
for(const [word,digit,base,slope] of [
 ["100",0,[256n,32n],[144n,16n]],["111",1,[-64n,-32n],[-16n,-16n]]
]){
 const a=apply(P0,word),b=apply(P1,word),d=sub(T(a,digit),a),e=sub(T(b,digit),b);
 if(String(ev(a,b))!==String(base)||String(ev(d,e))!==String(slope)||
    String(T(d,digit))!==String(d)||String(T(e,digit))!==String(e))
  throw Error("contact coefficients");
}
~~~
Here the values from ev are in units of 2D_normalization=16, using the same normalized Perron row as the parent notes.
