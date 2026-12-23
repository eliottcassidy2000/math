# COMPLETE inclusion-maximal binary entropy panel atlas

Extends [Gauss's maximum-cardinality and strict charts](https://github.com/eliottcassidy2000/math/commit/76182f49299e4087f92b09b4288cc0259bc3dbac) and our [exceptional maximal-11 lattices](https://github.com/eliottcassidy2000/math/commit/8554f97a6b55bcc5d477d77964216fbf42a385ca). On 35 planes of F2^4, **all 443,149 inclusion-maximal PSD panels** have been exactly enumerated, not merely those of largest size. 71 GL4 orbits, 47 under GL4 plus orthogonal complement: 23 self-dual and 24 paired. Their root lattice types are exactly nine listed below. This gives a larger chart metagraph than the 7->4 maximum-size boundary.

## Exact maximal-panel search
Label planes as triples x<y<x XOR y, x,y in 1..15. Gram H has diag2 and intersection1 offdiag. Fix first plane (transitivity). Keep ALL not-yet-selected single-chart admissible extensions, not just later indices. At each recursion choose only a higher index than the last, but retain earlier admissible candidates in Schur state for maximality checking. If no admissible candidate of either kind remains, current chart is inclusion-maximal. If only earlier candidates remain, discard: not maximal. Exact fraction-free Schur recursion:
```
dfs(A,ids,path,prev,rank):
  if len(ids)==0: record(path,rank); return
  for k in range(len(ids)):
    if ids[k]<=path[-1]: continue
    p=A[k,k] # nonnegative
    J=[j!=k: (A[k,j]==0 and A[j,j]>=0) if p==0
              else p*A[j,j]-A[k,j]^2>=0]
    if p==0: B=A[J,J]
    else: B=(p*A[J,J]-A[J,k]*A[k,J])/prev
    dfs(B,ids[J],path+[ids[k]],p if p>0 else prev,rank+(p>0))
```
Initial A=2H[J,J]-H[J,0]H[0,J], ids J=1..34, path [0], prev=2, rank1. Every division checked exact; zero pivots retain only zero coupling. By induction A positive scalar times Schur after chosen independent pivots; each surviving diagonal is >=0 and qualifies as an individual extension. Thus empty ids iff no extension, regardless of earlier labels. Every maximal panel containing plane0 has exactly one sorted path. Visited 1974581 recursive states, 121229794 exact divisions. Recorded 115335 maximal panels containing plane0, histogram by size:rank:
{"11:8":528,"9:8":40176,"8:8":4896,"7:6":4326,"10:8":11520,"11:7":2816,"9:9":81,"9:7":31104,"10:7":5760,"10:6":11248,"10:5":96,"8:6":768,"9:6":864,"8:7":1152}
Multiply each bin by 35/size via transitivity/double counting to get total443149. No maximal smaller than7, none larger11. Strict maximal panels of size8 count21420, of size9 count315; all others singular. Maximality, maximum rank and maximum cardinality are distinct strata.

## Full orbit and integral lattice census
Enumerate GL4 by all 20160 independent ordered images of standard basis; induce plane permutation. Orthogonal complement dual commutes up to conjugation with GL4. Start from one remaining fixed-plane mask, generate its full orbit, remove all anchored copies; repeat. For each representative, count full orbit and its fixed-plane hits (must equal orbit*size/35). Exactly47 orbits, 23 full=GL (self-dual) and24 full=2GL (dual pairs), hence 71 GL orbits. Here complete list of representative masks, sizes, ranks, orbit lengths and root types:
[
  {
    "rep": "8606744831",
    "rank": 8,
    "size": 11,
    "GL": 840,
    "full": 1680,
    "type": "E8"
  },
  {
    "rep": "393407",
    "rank": 8,
    "size": 9,
    "GL": 5040,
    "full": 10080,
    "type": "E8"
  },
  {
    "rep": "264255",
    "rank": 8,
    "size": 8,
    "GL": 630,
    "full": 1260,
    "type": "E8"
  },
  {
    "rep": "415",
    "rank": 6,
    "size": 7,
    "GL": 1260,
    "full": 1260,
    "type": "E6"
  },
  {
    "rep": "14495",
    "rank": 8,
    "size": 9,
    "GL": 5040,
    "full": 10080,
    "type": "E8"
  },
  {
    "rep": "8530079",
    "rank": 8,
    "size": 10,
    "GL": 10080,
    "full": 20160,
    "type": "E8"
  },
  {
    "rep": "2155874463",
    "rank": 8,
    "size": 9,
    "GL": 10080,
    "full": 20160,
    "type": "E8"
  },
  {
    "rep": "12935266463",
    "rank": 7,
    "size": 11,
    "GL": 2520,
    "full": 5040,
    "type": "E7"
  },
  {
    "rep": "6467616927",
    "rank": 8,
    "size": 10,
    "GL": 5040,
    "full": 10080,
    "type": "E8"
  },
  {
    "rep": "399391",
    "rank": 9,
    "size": 9,
    "GL": 315,
    "full": 315,
    "type": "A9"
  },
  {
    "rep": "9570335",
    "rank": 8,
    "size": 9,
    "GL": 2520,
    "full": 5040,
    "type": "E8"
  },
  {
    "rep": "47187999",
    "rank": 8,
    "size": 10,
    "GL": 5040,
    "full": 10080,
    "type": "E8"
  },
  {
    "rep": "43515935",
    "rank": 7,
    "size": 9,
    "GL": 20160,
    "full": 20160,
    "type": "E7"
  },
  {
    "rep": "4430757919",
    "rank": 7,
    "size": 9,
    "GL": 10080,
    "full": 20160,
    "type": "E7"
  },
  {
    "rep": "2166882335",
    "rank": 7,
    "size": 9,
    "GL": 10080,
    "full": 20160,
    "type": "E7"
  },
  {
    "rep": "1075976335",
    "rank": 7,
    "size": 10,
    "GL": 10080,
    "full": 10080,
    "type": "E7"
  },
  {
    "rep": "1616910479",
    "rank": 7,
    "size": 11,
    "GL": 1680,
    "full": 3360,
    "type": "E7"
  },
  {
    "rep": "34959",
    "rank": 6,
    "size": 7,
    "GL": 10080,
    "full": 10080,
    "type": "E6"
  },
  {
    "rep": "12650639",
    "rank": 7,
    "size": 9,
    "GL": 10080,
    "full": 10080,
    "type": "E7"
  },
  {
    "rep": "1078003855",
    "rank": 7,
    "size": 9,
    "GL": 10080,
    "full": 20160,
    "type": "E7"
  },
  {
    "rep": "33949839",
    "rank": 8,
    "size": 9,
    "GL": 20160,
    "full": 40320,
    "type": "E8"
  },
  {
    "rep": "42076303",
    "rank": 8,
    "size": 9,
    "GL": 20160,
    "full": 20160,
    "type": "E8"
  },
  {
    "rep": "404227599",
    "rank": 6,
    "size": 10,
    "GL": 560,
    "full": 560,
    "type": "E6"
  },
  {
    "rep": "4430759439",
    "rank": 6,
    "size": 10,
    "GL": 5040,
    "full": 5040,
    "type": "E6"
  },
  {
    "rep": "2433222159",
    "rank": 6,
    "size": 10,
    "GL": 5040,
    "full": 5040,
    "type": "E6"
  },
  {
    "rep": "71309839",
    "rank": 7,
    "size": 9,
    "GL": 10080,
    "full": 20160,
    "type": "D7"
  },
  {
    "rep": "19336792591",
    "rank": 7,
    "size": 10,
    "GL": 5040,
    "full": 10080,
    "type": "E7"
  },
  {
    "rep": "19402852879",
    "rank": 6,
    "size": 10,
    "GL": 1680,
    "full": 3360,
    "type": "D6"
  },
  {
    "rep": "4446552591",
    "rank": 6,
    "size": 10,
    "GL": 1680,
    "full": 3360,
    "type": "E6"
  },
  {
    "rep": "394759",
    "rank": 6,
    "size": 7,
    "GL": 210,
    "full": 210,
    "type": "E6"
  },
  {
    "rep": "17180218059",
    "rank": 7,
    "size": 11,
    "GL": 560,
    "full": 560,
    "type": "A1+E6"
  },
  {
    "rep": "611019",
    "rank": 6,
    "size": 10,
    "GL": 5040,
    "full": 5040,
    "type": "E6"
  },
  {
    "rep": "4739787",
    "rank": 6,
    "size": 10,
    "GL": 1680,
    "full": 3360,
    "type": "E6"
  },
  {
    "rep": "2152207051",
    "rank": 5,
    "size": 10,
    "GL": 168,
    "full": 336,
    "type": "D5"
  },
  {
    "rep": "21250763",
    "rank": 6,
    "size": 10,
    "GL": 5040,
    "full": 5040,
    "type": "E6"
  },
  {
    "rep": "17717002955",
    "rank": 8,
    "size": 9,
    "GL": 10080,
    "full": 20160,
    "type": "E8"
  },
  {
    "rep": "537395915",
    "rank": 6,
    "size": 8,
    "GL": 3360,
    "full": 3360,
    "type": "E6"
  },
  {
    "rep": "26306707659",
    "rank": 8,
    "size": 9,
    "GL": 10080,
    "full": 20160,
    "type": "E8"
  },
  {
    "rep": "2705588875",
    "rank": 6,
    "size": 10,
    "GL": 5040,
    "full": 5040,
    "type": "E6"
  },
  {
    "rep": "19331809931",
    "rank": 7,
    "size": 9,
    "GL": 5040,
    "full": 10080,
    "type": "E7"
  },
  {
    "rep": "5402429579",
    "rank": 6,
    "size": 10,
    "GL": 3360,
    "full": 3360,
    "type": "E6"
  },
  {
    "rep": "23626516619",
    "rank": 6,
    "size": 9,
    "GL": 3360,
    "full": 3360,
    "type": "D6"
  },
  {
    "rep": "2692745355",
    "rank": 8,
    "size": 8,
    "GL": 20160,
    "full": 20160,
    "type": "E8"
  },
  {
    "rep": "17247109259",
    "rank": 6,
    "size": 7,
    "GL": 10080,
    "full": 10080,
    "type": "D6"
  },
  {
    "rep": "8053063819",
    "rank": 7,
    "size": 8,
    "GL": 5040,
    "full": 5040,
    "type": "E7"
  },
  {
    "rep": "9164818443",
    "rank": 8,
    "size": 9,
    "GL": 10080,
    "full": 10080,
    "type": "D8"
  },
  {
    "rep": "26240745987",
    "rank": 6,
    "size": 10,
    "GL": 168,
    "full": 168,
    "type": "E6"
  }
]
Reproduce lattice classification by splitting the overlap graph into connected components. For each component, find rank r and gcd determinant D of all nonzero principal r-minors using exact determinants. Since the even integral lattice is generated by the norm-two chart vectors, connected components are irreducible simply-laced root lattices. A_r has determinant r+1, D_r determinant4, E6/E7/E8 determinant3/2/1. These rank and determinant pairs here uniquely distinguish every component. Summing:
{"E8":209580,"E6":50918,"E7":134400,"A9":315,"D7":20160,"D6":16800,"A1+E6":560,"D5":336,"D8":10080}
Numbers of full orbits in each lattice type:
{"E8":14,"E6":14,"E7":11,"A9":1,"D7":1,"D6":3,"A1+E6":1,"D5":1,"D8":1}
The exceptional E8,E7,E6 components dominate (394898 panels together), including unimodular E8 at 209580. Classical D5,D6,D7,D8 and strict A9 form the remainder with one mixed A1+E6 type. This is an exact finite exceptional/classical lattice dictionary. Rank9 maximal charts all A9; maximum cardinality11 has E8,E7,E6+A1 only, as previously reported. The duality and connected-root classifications are different quotients, and the integer determinant is a retained integral defect independent of real PSD.

Roots: [subspace entropy Möbius positivity](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/subspace-entropy-gram-mobius-positivity.md), [projective seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-frobenius-marks-and-integral-projective-seams.md), [marked strict flag](https://github.com/eliottcassidy2000/math/commit/a59b39201a14d225211bb2271acf6015ebaf9173). No classification of larger q or n claimed. The exact algorithm, orbit masks and root counts provide reproducible all-maximal data for subsequent tournament metagraph comparisons.
