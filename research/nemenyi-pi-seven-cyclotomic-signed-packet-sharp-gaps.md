# Signed cyclotomic packet obstructions: seven exact asymptotic gaps and infinite lifted families

2026-12-22. A deterministic denominator sieve for the eventual {6,7} problem, not an existence proof for the required pi approximants.

Let C be the set of decimals using only 6 and 7. Put B=10^h. For each squarefree composite m in {6,10,14,15,21,30,42}, let Q=Phi_m(B). We prove

    min_(x in C) ||Qx|| = (gamma_m+O_m(1/B)) B^(-L_m)

as h→infinity, with the following exact values. S_t lists the possible next signed packet values after t consecutive packet values equal to 3.

| m | degree d | L | S_0 through S_L | gamma | q-approximation exponent 1+L/d |
|---:|---:|---:|---|---:|---:|
| 6 | 2 | 0 | {-1,0,1,2} | 1/9 | 1 |
| 10 | 4 | 1 | {-2,-1,0,1,2,3}; {-2,-1} | 4/9 | 5/4 |
| 14 | 6 | 1 | {-3,-2,-1,0,1,2,3,4}; {-3,-2,-1} | 1/3 | 7/6 |
| 15 | 8 | 1 | {-3,-2,-1,0,1,2,3,4}; {-3,-2,-1,0,1} | 2/9 | 9/8 |
| 21 | 12 | 2 | {-4,-3,-2,-1,0,1,2,3,4,5}; {-4,-3,-2,-1,0,1,2,3}; {-4,-3} | 2/3 | 7/6 |
| 30 | 8 | 2 | {-3,-2,-1,0,1,2,3,4}; {0,1,2,3,4}; {0,1,2} | 1/9 | 5/4 |
| 42 | 12 | 2 | {-4,-3,-2,-1,0,1,2,3,4,5}; {-2,-1,0,1,2,3,4,5}; {-1,0,1,2} | 1/9 | 7/6 |

Thus the order-21 gap has sharp leading constant 2/3 (the weaker previously available power-of-B gap follows). Orders 30 and 42 have exact matching run length two although their relaxed summed carry width allows four. The m=14 obstruction has a genuinely different sign choice from m=15.

## Signed decimal packet language and general obstruction

Write P(X)=Phi_m(X)=sum_(j=0)^d c_j X^j, c_j integral. In all seven cases P(1)=1 and coefficient positive and negative mass p=sum max(c_j,0), q=sum max(-c_j,0) have p-q=1, p+q<=9. These conditions also give the following general obstruction for ANY polynomial P with those properties and P(10^h)>0.

For x=2/3+sum_(n>=1)b_n 10^-n, b_n binary, the fractional circle value of P(B)x is
    F = 2/3 + sum_(n>=1) s_n 10^-n mod 1,
    s_n=sum_j c_j b_(n+jh).
Here P(B) is 1 mod 3. Each signed digit s_n lies in [-q,p], so F∈[2/9,11/9]. To hit an integer it must equal 1, requiring sum_(n>=1)(s_n-3)10^-n=0. The first nonzero coefficient dominates the entire subsequent tail, since |s_n-3|<=7<9; equality holds iff all s_n=3.

For any fixed lane i mod h, consecutive packet values are the convolution P of one binary sequence. They cannot all equal 3: if k consecutive packets do, their sum 3k is at most the positive coefficient mass of P(X)(1+X+...+X^(k-1)). The sum of the coefficients of that product is k; its negative mass is bounded independently of k, because for k>=d the interior coefficients are all 1. Thus the longest 3-run L is finite, explicitly bounded by the summed coefficient test.

For clarity, if A_i=sum_(j=0)^i c_j then for k>=d the positive mass is exactly
    k + sum_(i=0)^(d-1) max(0,-A_i,A_i-1).
Consequently a computable L suffices even when no finite automaton census is practical. In the seven named cases use the exact binary window replay below. A 3-run of length L+1 cannot occur even in the very first lane, so a mismatch occurs by digit Lh+1. Leading-term domination gives a uniform gap >= (2/9)*10^(-Lh-1) from 1; the distances to 0 and 2 are bounded below by constants. This proves absolute exclusion for every h, not merely asymptotically.

## Sharp leading constants, including the upper-side competition

Each of the h lanes is independent. The signed alphabet has width p+q<=9; lexicographic comparison orders the real series (ties possible at the maximal tail but do not reverse order). For all named cases S_L contains only digits <3. The closest point BELOW 1 therefore matches all L complete h-digit blocks of 3 and then chooses the maximum a=max S_L independently at each lane. This is feasible because the lanes use disjoint bits. Any earlier below-target mismatch is lexicographically farther. The leading distance is
    B^(-L) ((3-a)/9 + O(1/B)).
All later blocks contribute only O(B^(-L-1)). For L=0, this same formula applies.

To approach 1 from ABOVE, the latest possible first mismatch is at the last lane of the last block t<L for which S_t contains something >3. If t=L-1, take b=min(S_(L-1) intersect {4,5,...}) at lane h, and choose min S_L at every other lane in the following block. Its leading distance is
    B^(-L) (b-3+(min S_L-3)/9 + O(1/B)).
Every earlier above-target mismatch is lexicographically farther (and if t<L-1 its distance is larger order than B^-L). The exceptional lane's later contributions are O(B^(-L-1)). If there is no above-target mismatch possible, this branch is absent. Taking the smaller side gives the table. In particular for m=14 the above-side constant 1/3 beats the below-side 4/9; for m=21 no above mismatch can occur at t=1 after the first packet 3, so 2/3 is the sharp constant. For m=6 the distance to 0 is larger than the 1/9 candidate; for the other orders the chosen distance tends to zero, while 0 and 2 stay a fixed distance away.

Exact packet sets (integer replay):
```js
let data=[[6,[1,-1,1],0],[10,[1,-1,1,-1,1],1],[14,[1,-1,1,-1,1,-1,1],1],[15,[1,-1,0,1,-1,1,0,-1,1],1],[21,[1,-1,0,1,-1,0,1,0,-1,1,0,-1,1],2],[30,[1,1,0,-1,-1,-1,0,1,1],2],[42,[1,1,0,-1,-1,0,1,0,-1,-1,0,1,1],2]];
let expected=[[[-1,0,1,2]],[[-2,-1,0,1,2,3],[-2,-1]],[[-3,-2,-1,0,1,2,3,4],[-3,-2,-1]],[[-3,-2,-1,0,1,2,3,4],[-3,-2,-1,0,1]],[[-4,-3,-2,-1,0,1,2,3,4,5],[-4,-3,-2,-1,0,1,2,3],[-4,-3]],[[-3,-2,-1,0,1,2,3,4],[0,1,2,3,4],[0,1,2]],[[-4,-3,-2,-1,0,1,2,3,4,5],[-2,-1,0,1,2,3,4,5],[-1,0,1,2]]];
for(let [idx,[m,c,L]] of data.entries()){
 let d=c.length-1,sets=[];
 for(let t=0;t<=L;t++){
  let S=new Set;
  for(let mask=0;mask<2**(d+t+1);mask++){
   let f=i=>c.reduce((v,z,j)=>v+z*((mask>>(i+j))&1),0);
   let ok=true;for(let i=0;i<t;i++)if(f(i)!==3){ok=false;break}
   if(ok)S.add(f(t));
  }
  sets.push([...S].sort((a,b)=>a-b));
 }
 if(JSON.stringify(sets)!==JSON.stringify(expected[idx]))throw Error("packet sets");
 if(sets[L].includes(3)||!sets.slice(0,L).every(x=>x.includes(3)))throw Error("run length");
}
```

The maximal tested mask length is 15, so all bit operations are exact.

## Infinite families and the pi-specific burden

For any m whose radical is one of the seven base orders, Phi_m(X)=Phi_rad(m)(X^(m/rad(m))). Thus put B'=10^(h*m/rad(m)) and use the same constants and exponents. This produces seven infinite index families of denominator grids with a uniform explicit forbidden interval. No assumption on primality of the cyclotomic value is needed.

If an eventual {6,7} tail of pi begins after N places then x={10^N pi} in C. For any rational p/Q, ||Qx||<=10^N Q |pi-p/Q|. Infinitely many approximants on ANY named denominator family with error o(Q^(-1-L/d)) therefore contradict the required gap. For m=6 (and radical-6 extensions) already liminf_h ||Phi_m(10^h)pi||=0 suffices. The standard irrationality exponent information gives no guarantee of such sparse special denominators. The two signed-packet cases originally examined at 15 and 21 are therefore part of one explicit run-length mechanism, rather than an extrapolation to pi.

Three older routes:
* [Riesel cubic torus map](https://github.com/eliottcassidy2000/math/commit/636032d3d484df711e71750641b3d38fc8667c73): selecting the irreducible cyclotomic factor, not treating all geometric-return grids as equivalent.
* [Ordered Collatz/Ferrers run switches](https://github.com/eliottcassidy2000/math/commit/674d847518e5d2b54be1b993230cbf80b618df6d): a named finite run length is the correct invariant of a signed carry recurrence, rather than the total number of allowable single-site states.
* [First two-tiling Pascal/Ferrers multiplication sheets](https://github.com/eliottcassidy2000/math/commit/28a8e9691c478b94510f88d8433c4e6e65bc0637): one retains the row/lane identity on every overlapping packet. The polynomial partial sums give a true global obstruction to an infinite lane, while the exact local census sharpens its maximal run. The transfer is a signed arithmetic packet, not a tournament isomorphism claim.
