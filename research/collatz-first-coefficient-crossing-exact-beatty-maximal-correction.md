# Exact maximal +1 correction at the first coefficient crossing: a Beatty boundary

Strengthen [Euler's first-crossing bound](./euler-collatz-infinite-height-cylinder-finite-boundary.md) and the [operator-ring solution](./collatz-operator-ring-zeckendorf-cylinders-exact-moment-recurrence.md). The maximal additive correction is not merely bounded by o/3: it is determined exactly by a mechanical word, the same type of marked irrational-rotation boundary as the Zeckendorf/Ferrers constructions.

For the shortcut map T, take a word with o≥1 odd steps whose first coefficient contraction is at t. Write β=log₂3, α=1/β, and P=3^o. Necessarily
[
 t=\lfloor o\beta\rfloor+1,\qquad 2^{t-1}\le P<2^t.
]
The affine correction c has one term 2^{i_j}3^{o-1-j} for the j-th odd operation (zero-based odd index j=0,...,o−1, at shortcut index i_j). Because the first t−1 coefficient prefixes have not contracted, just before that operation one has 2^{i_j}≤3^j. Therefore
[
 i_j\le \lfloor j\beta\rfloor.
]
All these bounds can be attained **simultaneously** by the greedy delayed-odd word whose prefix odd counts are ceil(α k) for k<t, and which ends with an even step. Its odd positions are exactly floor(jβ). Hence
[
 \boxed{c_{\max}(o)=\sum_{j=0}^{o-1}2^{\lfloor j\beta\rfloor}3^{o-1-j}.}
]
This is the exact maximum over the first-contracting words with o odds, irrespective of the dyadic seed residue. At the other extreme choose the first o operations odd and the rest even. This is also a legal first-crossing word and gives the exact minimum c_min=3^o−2^o, since i_j≥j. The extremal words are unique as words (strictly increasing powers in each term).

The maximum gives the exact universal finite height fence
[
 H_{\max}(o)=\left\lfloor\frac{c_{\max}(o)}{2^{\lfloor o\beta\rfloor+1}-3^o}\right\rfloor.
]
A positive seed above this bound must drop at its first coefficient crossing with o odd operations, regardless of its branch. A seed below it may or may not be an exception; it still has to meet the exact residue condition and the marked first-hit history. This is not a proof of the Terras conjecture.

## Arithmetic structure of the correction budget

Dividing by P,
[
 \frac{c_{\max}(o)}{3^o}=\frac13\sum_{j=0}^{o-1}2^{-\{j\beta\}}.
]
Because β is irrational, the fractional parts are equidistributed. The per-odd charge tends exactly to
[
 \lim_{o\to\infty}\frac{c_{\max}(o)}{o3^o}
 =\frac13\int_0^1 2^{-x}\,dx=\frac1{6\log 2}.
]
Thus the exact worst charge is asymptotically 0.240449... per odd operation instead of 1/3; the uniform large-o leading factor is reduced by 1/(2 log 2). The height fence still has genuine spikes at exceptionally close dyadic-ternary rational comparisons, explaining why an average correction alone does not resolve the survivor branch.

This makes the irrational rotation, the Beatty/Ferrers boundary and the linear affine operator product the *same extremal construction*. The missing integer mark is the unique dyadic residue of that word, not the geometry of its average slope.

## Exact finite height ledger

The recurrence is integer-only:
[
 P_{o+1}=3P_o,\quad c_{\max}(o+1)=3c_{\max}(o)+2^{\lfloor\log_2 P_o\rfloor}.
]
The integer floor of log₂ P is its bit length minus one; no floating-point comparisons are used to pick the near-resonances. Over o=1,...,20,000 (first coefficient crossing t≤31,700), there are 34 successive strict height records. The largest is 206,178,386 at o=15,601,t=24,727; the cruder charge bound there is 285,814,986. In particular, for every seed exceeding 206,178,386 whose first coefficient crossing occurs within this range, descent is automatic. The finite exception tests now depend only on that bounded initial segment, not on enumerating every parity word.

Last ten records (o,t,exact height fence,looser o/3 bound):
```
[[9616,15241,"5624777","7795714"],[10281,16295,"6728242","9325297"],[10946,17349,"8129266","11267375"],[11611,18403,"9966964","13814799"],[12276,19457,"12483181","17302830"],[12941,20511,"16138786","22370352"],[13606,21565,"21934179","30404188"],[14271,22619,"32525517","45086468"],[14936,23673,"58068030","80495027"],[15601,24727,"206178386","285814986"]]
```

### Exact replay
```js
let P=1n,C=0n,rec=[],best=-1n;
for(let o=1;o<=20000;o++){
 C=3n*C+(1n<<BigInt(P.toString(2).length-1));P*=3n;
 let t=P.toString(2).length,D=(1n<<BigInt(t))-P,H=C/D;
 if(H>best){best=H;rec.push([o,t,String(H),String((BigInt(o)*P)/(3n*D))])}
}
if(rec.length!==34||best!==206178386n||rec.at(-1).join()!=="15601,24727,206178386,285814986")throw Error("ledger");
```

Archive transfer: the Beatty boundary is the same floor-cut mechanism underlying the Zeckendorf guarded addresses; the signed multiplication-table wedge's marked first crossing is retained by t; the common-height atlas says to retain D and c in one integral frame rather than separately rounding the spectral slope. This is an exact universal extremal law, not a solution of the infinite noncontracting positive-address question.
