# Sparse marked edits separate the tournament spectral and Collatz clocks

[Euclid's nested reversal towers](https://github.com/eliottcassidy2000/math/commit/7846f0b71e2de450c983398645b81aae22960455) program two finite clocks independently. The same nested construction can keep **every old core arc common**, on the same vertex labels: put apex contact word x on one side and its mirror on the other, rather than reversing the complete core. The number of single-arc edits between the marked boards is exactly the support of their signed contact polynomial. In this physical model, first spectral discrepancy at degree 3, 5, or 7 takes exactly the following edit budgets:
```
degree            3    5    7
odd core order    2    6   10
even core order   2    8   12
```
These optima are unchanged by any prescribed common finite odd-start Collatz parity prefix and either chosen direction of the next-bit split. The theorem prices contact reversal with a common marked transitive core; it is not an unrestricted minimum over arbitrary pairs of tournaments.

## The marked lift

Write y=reverse(x) and P(q)=sum_i (x_i−y_i)q^i. Both cores have the same linear order. The two standard formulas from [the reversal computation](https://github.com/eliottcassidy2000/math/commit/ab8620f77427970622e6f0c05aeeb870aaa6ba4a) are
```
F_x(z)−F_y(z)=z² P(1+z),       H_x−H_y=P(0)−P(2).
```
Reversing exactly the apex arcs indexed by support(P) turns one labeled tournament into the other; any path in the labeled single-arc edit cube must reverse each of these at least once. Replacing x by x·complement(x)·complement(x)·x and y by its mirror preserves the old contact words on the same first-block labels on both sides. It multiplies P by (1−q^n)(1−q^(2n)), increasing order at one by two and support by four. Equal zero padding inserts vertices outside the previous core on both boards, preserves all existing contacts and the edit support, and only raises the dyadic clock. A common ordinal suffix leaves support and the spectral delay unchanged. Thus the entire sequence can be induced-nested with one common marked embedding each time, while costing 2·4^((d−3)/2) differing apex arcs at first discrepancy d if started from x=10. No dependence on the Collatz-prefix length appears in this upper bound.

For any seed below, P(0) is ±1. Padding by t≥1 on both ends makes P(0)=0 and gives v₂(H_x−H_y)=t. The common odd ordinal multipliers from Euclid's proof tune H_x to the residue of the prescribed prefix followed by its chosen next bit. The other count differs by 2^t modulo 2^(t+1). The parity words are the first parities of the shortcut Collatz map (see [Lagarias's statement of Terras's parity coordinates](https://web.williams.edu/Mathematics/sjmiller/public_html/372Fa15/addcomments/Lagarias_3x%2B1AndItsGeneralizations.pdf#page=5)). Pad further to prescribe longer prefixes, and append common tuning blocks without removing old vertices.

## Sharp contact support via signed sums of powers

Center the monomials at (n−1)/2 and write q=exp(z). An antisymmetric pair of monomials contributes a signed sinh term. The order at one is the order at z=0, so first discrepancy at degree 2j+3 means that the first j odd moments of the positive offsets vanish and the next is nonzero. Let r be the number of active mirror pairs; the edit count is 2r. Use ordinary positive offsets for odd n and doubled positive offsets for even n (then they are all odd). All offsets in a signed relation are distinct.

* No moment condition: r=1, any core parity.
* First moment zero: r≥3; at even n, r is even by parity of the signed sum. Attaining sets are {1,2} vs {3}, and {1,7} vs {3,5} at even n. Their cubic moment differences are nonzero.
* First and third moments zero: r≥5. One positive offset versus several cannot work, by strict superadditivity of the cube. With two on each side, an equal sum and equal cubic sum force equal product and therefore the same unordered pair. At even n r must again be even. Attaining sets are {7,8} vs {1,5,9}, and at even n {3,15,17} vs {5,11,19}. Their fifth differences are nonzero.

The witness core lengths are respectively 3 or 2, 7 or 8, and 19 or 20, before zero padding. These optimize edit support, not the smallest possible core order.

You can also keep any one of these edit budgets and make the *ratio* of counts arbitrarily far from one. Before padding, dilate every monomial index by an odd factor s, writing zeros at the unused contact sites. The word and its mirror then have their first ones separated by at least s sites, because their boundary bits differ. For a word with final zero and first one at p, its path count lies between 2^(n−2−p) and 2^(n−p)+n, by the prefix-sum formula. Thus the ratio of the larger count to the smaller is at least a positive constant times 2^s as s→∞. Dilation preserves order at one, zero padding restores the same dyadic clock t, and the common ordinal tuning multiplier cancels in the ratio. This is a finite trajectory statement and does not imply Collatz descent or absolute spectral descent.

## Exact finite check

```js
const rows=[[3,2,"10",2,1,"5","3","2"],[5,7,"0110001",6,3,"73","115","-42"],[5,8,"10010110",8,3,"241","151","90"],[7,19,"0110000000100010001",10,5,"288785","454139","-165354"],[7,20,"01100000100010010001",12,5,"579117","911127","-332010"]];
function H(v){let h=1n,w=0n,p=0n;for(const s of v){const x=BigInt(s);
 if(!x)h+=w+p;w=2n*w+x;p=x;}return h;}
function bin(i,k){if(i<k)return 0n;let a=1n;
 for(let j=1;j<=k;j++)a=a*BigInt(i-j+1)/BigInt(j);return a;}
for(const [d,n,x,m,k,h,j,D] of rows){
 const y=[...x].reverse().join("");
 if([...x].filter((b,i)=>b!==y[i]).length!==m||k+2!==d)throw Error("support");
 for(let q=0;q<=k;q++){
   const v=[...x].reduce((a,b,i)=>a+BigInt(+b-(+y[i]))*bin(i,q),0n);
   if(Boolean(v)!==(q===k))throw Error("spectrum");
 }
 const A=H("0"+x+"0"), B=H("0"+y+"0");
 if(String(A)!==h||String(B)!==j||String(A-B)!==D||((A-B)&3n)!==2n)throw Error("clock");
}
```

## Three earlier mechanisms used in this pass

* [March marked tiling-edge thickness](https://github.com/eliottcassidy2000/math/blob/c2ed46e1165710625b9c1c8caf9954b5fc5eb7b2/04-computation/edge_thickness_s206.py) separates a literal edit from its quotient fiber. Here core reversal as an unmarked isomorphism must be replaced by the same explicit embedding on both towers.
* [July single-cell Farey moments](https://github.com/eliottcassidy2000/math/blob/9b794d7af0597c3cd6c6b1ab112c620f7f21b6db/04-computation/lean/TournamentH7/TournamentH7/LRCFareyCellMoment.lean) motivated testing which low moments are truly forced by the atomic geometry. Here reflection kills even centered moments before any arithmetic constraint is imposed.
* [November two-history marked packing](https://github.com/eliottcassidy2000/math/blob/3e1b4f809afd7450a80ff2f0a7bcb532843e3ffb/05-knowledge/results/two_history_tournament_abc_fixed_point_20261130/MARKED_PHASES.md) separates two expressions for one invariant from literal marked histories. The common ordinal suffix preserves multiplicative ratios here, but its marked packing polynomial is not the ordinary spectral polynomial.
