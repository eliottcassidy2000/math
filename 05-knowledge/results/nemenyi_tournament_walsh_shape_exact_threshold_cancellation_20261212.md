# Exact cut-deck thresholds when signed Walsh circuits cancel

An odd signed XOR circuit is not always enough to show a deck difference at its own cost. Two equal-weight circuits can cancel. The exact replacement is the signed coefficient of a whole **incidence shape**, allowing repeated modes. For arbitrary reference signs this gives a necessary and sufficient test at every order, and there are genuine delays of unbounded length after the first odd circuit.

This uses the antipodal cut of [the first signed-circuit lemma](https://github.com/eliottcassidy2000/math/commit/9307ce023600364d3e394df316e7c5680717b84c). The bipartition is visible, but neither axis labels nor individual row signs are visible. We make no claim about deterministic unmarked whole-tournament decks.

## The complete weighted shape test

Let the two column multiplicity functions be \(m(x)=h+\sum a_S\chi_S(x)\) and \(m'(x)=h+\sum a'_S\chi_S(x)\) on \(\{\pm1\}^D\). Assume they are nonnegative integers. The two constant terms agree. For a multiset \(H=(S_1,\ldots,S_j)\) of nonempty subsets of \(k\) abstract axes, assume all axes occur and their incidences are even. Define its cost and its signed shape sum by
\[
   c(H)=k+j,\qquad
   M_H(a)=\sum_{f:[k]\hookrightarrow[D]}\prod_{i=1}^j a_{f(S_i)} .
\]
The first differing bipartition-only induced cut deck has order exactly
\[
   L=\min\{c(H):M_H(a)\ne M_H(a')\},
\]
with infinity if the set is empty. Repeated modes are a real part of the test; they are not an assumption about repeated vertices in an induced motif.

For necessity, fix a selected row tuple. Each required column pattern gives a projected word or is impossible, and the number of distinct column assignments is a product of falling factorials in the projected multiplicities. This is a polynomial of degree at most the number of selected columns. Every monomial involves only the axes touched by the rows. The full cut count is invariant under simultaneously swapping the two rows of any axis and translating words, and under permuting axes. Average its polynomial under this group. The first average kills all monomials with an odd axis incidence; the second turns each survivor into a constant multiple of \(M_H\). A constant or an empty-mode factor is shared by the two profiles. Thus motifs through order \(v\) cannot differ unless some shape of cost at most \(v\) differs.

For sufficiency take a minimizing shape. Use its incidence pattern as a signed moment: place its \(k\) axes into distinct physical rows, allow the \(j\) column slots to choose physical columns **with replacement**, and multiply the cut signs of the incidences. Sum over placements. This moment is a linear combination of induced cut deck entries through order \(k+j\): partition the column slots by the coincidences of their selected vertices and group each contribution by its induced pattern. For placements whose rows lie on distinct axes, each column sum gives \(2^D a_{f(S_i)}\); all row signs disappear because every abstract axis has even incidence. The total of these placements is \(2^{k+Dj} M_H(a)\).

For placements with two rows on an antipodal pair, group them by their equality pattern of physical axes. Collapse coincident axes, taking the XOR of their incidences within each column slot. Once again the physical row sign average kills every shape with an odd axis incidence. The surviving classes are constant multiples of shape sums on strictly fewer than \(k\) axes, with empty modes contributing \(h\). They agree at the minimum by its definition. Thus the signed moment difference is exactly \(2^{k+Dj}(M_H(a)-M_H(a'))\ne0\). The induced deck at that order must differ.

## An arbitrarily long delay with just one additional mode

Take two disjoint triangular packets on axes \(\{1,2\}\) and \(\{3,4\}\), each with the two singleton modes and their union. Set every singleton amplitude to \(1\). The reference pair of union amplitudes is \((+1,-1)\); the comparison pair is \((-1,+1)\). Add the same positive unit-amplitude tag \(T=\{1,5,\ldots,4+q\}\) to both cuts, for \(q\ge1\). Use \(h=7\) so both multiplicity functions are nonnegative. The two triangle circuits both cost five.

A shape monomial with no tag cancels against its image under exchanging the packets. Any nonzero sign-sensitive shape monomial with a tag must use the tag at least twice: each of its fresh axes occurs nowhere else. Moreover the odd-occurrence set of untagged modes must contain exactly one of the two whole triangles, since each packet has just its one XOR relation and sign difference requires odd flip parity. Such a monomial costs at least \(5+(q+2)=q+7\), and using the second triangle instead of the first costs at least \(q+8\) because the tag then adds \(q+1\) axes. At cost \(q+7\), the shape of the first triangle with two copies of the tag has a positive contribution from its displayed labeling. Every nonzero tag-dependent contribution at that cost uses the first triangle and has the same positive difference. Tag-free contributions still cancel under packet exchange. Hence the first differing deck is exactly \(q+7\). The gap above the first odd-circuit cost is \(q+2\).

The case \(q=1\) gives five axes and an exact delay from order five to order eight. For fixed maximum tag size, the example bounds the delay it exhibits; it does not assert a general upper bound for bounded-size tags.

## Direct agreeing-column check

There is also a nonnegative read for the explicit examples: count unordered sets of five columns agreeing on each of (q+2) selected rows. At this first possible total order its difference is exactly (2^{10+2(q+2)}). The two copies of the tag give the divisor (2!) in the top binomial coefficient, canceling the factor two from the sign difference. No other tag-dependent term is possible at that cost, and tag-free terms cancel in pairs. The following replay computes the projected word histograms directly; it finds the agreeing-column threshold and leading gap for (q=1,ldots,5).


```js
const pop=x=>{let z=0;while(x){x&=x-1;z++}return z};
const C=(n,k)=>{if(n<k)return 0n;let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n-i+1)/BigInt(i);return z};
function check(q) {
 const D=4+q,U=(1<<D)-1,tag=(U^15)|1,S=[1,2,3,4,8,12,tag];
 const profiles=[[1,1,1,1,1,-1,1],[1,1,-1,1,1,1,1]]
   .map(sign=>Array.from({length:1<<D},(_,x)=>7+S.reduce((t,m,i)=>t+sign[i]*(pop(x&m)%2?-1:1),0)));
 let first=Infinity,diff=0n;
 for(let k=1;k<=2*D;k++)for(let j=1;k+j<=q+7;j++){
   let gap=0n;
   for(let A=1;A<=U;A++){
     const d=pop(A);
     if(k<d||k>2*d)continue;
     const ways=C(d,k-d)*(1n<<BigInt(2*d-k));
     const v=[new Int32Array(1<<D),new Int32Array(1<<D)];
     for(let x=0;x<=U;x++){v[0][x&A]+=profiles[0][x];v[1][x&A]+=profiles[1][x]}
     let subtotal=0n;
     for(let x=A;;x=(x-1)&A){
       subtotal+=C(v[0][x],j)-C(v[1][x],j);
       if(!x)break;
     }
     gap+=ways*subtotal;
   }
   if(gap){first=Math.min(first,k+j);if(k===q+2&&j===5)diff=gap}
 }
 const predicted=1n<<BigInt(5*(D-q-2)+2*(q+2));
 if(first!==q+7||diff!==predicted)throw Error([q,first,diff,predicted]);
 return [q,first,String(diff)];
}
for(let q=1;q<=5;q++)console.log(check(q));
```
