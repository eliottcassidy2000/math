# Fibonacci tiles across a Pascal seam
December 12, 2026. Exact bounded-frontier theorem, marked tournament compiler, and a synchronized clock test. None claims the full Gilbreath or Lonely Runner conjectures.

## What the 89-cell picture changes
Use F_1=F_2=1 and allow the digits F_2,F_3,... . The pictured diagonal staircase splits into the zero and one options for its top Fibonacci digit: [0,F_{j+1})=[0,F_j) ⊔ (F_j+[0,F_{j-1})). For the second interval the neighboring digit is fixed at zero. Size 89 therefore decomposes as 55+34; the smaller choices recurse in the same way. This is a one-bit rule for legal juxtaposition. It does not say what a future process sees at the boundary. Compare Kaczynski's lag-eight 55→47 cyclic guard and full 2×2 seam transfer, [9540d76](https://github.com/eliottcassidy2000/math/commit/9540d76d65bfd7727ad3d8932b9f03aa4c385df9) and [0b08cb6](https://github.com/eliottcassidy2000/math/commit/0b08cb6bb155692c0e42825efba6d5d55eb1e0f9). The following instead treats the arrival of a single nonbinary value.

## Arrival theorem
Put (b_(n−1),...,b_1,b_0,h) on a row with binary b and integer h≥1. Iterate absolute adjacent differences. Its final entry is >1 iff wt(P_n b)≤h−2. Here P is the unit lower triangular Pascal matrix over F₂. On the diagonal first touched by h, the value compared against the traveling entry at time t is c_t=Σ_j binom(t,j)b_j mod 2. This follows because its entire past cone is binary and |x−y|=x XOR y there. Initially the frontier has value h; while it is at least two it spends c_t, and once binary it stays binary. Thus the number of spent unit chips, not the bare word weight, controls the arrival. Binary interiors here model a normalized {0,2} sea; no assertion that prime-gap rows always have this form.

Binomial inversion gives P_n²=I. At powers of two, Lucas gives P_(2m)=[[P_m,0],[P_m,P_m]], and therefore P_(2^d)=P_2^⊗d. This is an in-place CNOT butterfly. The missing lower-left block is precisely the effect of the first half on the second. This connects the earlier [dyadic Gilbreath expansion](https://github.com/eliottcassidy2000/math/commit/2f7439cb1d2ab7f99639e2cc6f14a82d559a7db2) to the [Fibonacci pyramid](https://github.com/eliottcassidy2000/math/commit/28e4bd43508d3d4af01fad7938d0f8dcda1eedbb) with both readings intact: retain a marked rail until its future probe is specified.

## Exact guarded enumeration
Now insist no adjacent b's are both one. For h=2 only b=0 arrives above one. For h=3 there are 1+ceil(n/2) such prefixes: in addition to 0, the rail is e_k, whose inverse b_j=1[k is a bit-submask of j] passes the guard iff k is odd or is the last index. For h=4 include the rails e_k+e_l, k<l.
- Both odd always work.
- Even k works iff l=k+1: otherwise the first pair at k,k+1 is 11, whereas l=k+1 cancels on all odd positions.
- For k=2a+1, l=2b, the even/odd pair at u is (v_b(u),v_b(u) XOR v_a(u)), v_x(u)=1[x⊆bit u]. If l isn't last, legality within pairs requires a⊆bit b, tested at u=b. Across pairs, a failing carry can only occur just before a superset of b at which subtraction of 1 clears a required bit. The changed required bit is then the lowest set bit of b. Requiring that bit in a suffices, and u=b−1 shows necessity. If l is last, only the predecessor test v_a(b−1)=0 remains, since k<l implies a≤b−1 and there is no pair at u=b.

With m=floor(n/2) the exact count is
  1+ceil(n/2)+binom(m,2)+m + Σ_{b=1}^{m−1}(2^(wt(b)−1)−1)
    + 1_{n odd,m≥1}(m−2^wt(m−1)).
The dyadic simplification for n=2^d, d≥1, is binom(m,2)+m+(3^(d−1)+3)/2. The ternary factor isn't fitted: summing the number of submasks over d−1 binary coordinates gives three local states (absent from both, present only in the outer mask, present in both). Numerically 8:16, 16:51, 27:127, 32:178, 64:651. For every fixed h the number is ≤Σ_{j≤h−2} binom(n,j), exponentially small as a fraction of the F_(n+2) abstract guarded prefixes. This is not a random-prime estimate.

## From two tilings to a finite tape with constraints
Fix the spine on n+1 sites. For each off-diagonal pair i<j in an n×n binary square, map positions (i,j),(j,i) to the two presentations' shared chord (i,j+1), indexing from 1. Keep the n diagonal bits as separate marks. Same marked presentation means the halves agree; a genuine complementary presentation pair has opposite chord values. A general square belongs to neither special slice by default.

On a marked tournament, an orientation bit is a variable, but a gate is a predicate with named ports. Take fresh triangles, encode the bits relative to a cyclic orientation, and ask for transitivity. That predicate is NAE: only 000 and 111 are cyclic. A pinned 1 gives the no-adjacent guard, and a pinned 0 gives an OR clause. Write AND as NAE(x,y,not z), (not z OR x), (not z OR y). To copy two slot arcs on disjoint pairs of vertices, link their four endpoints into a marked cycle using two fresh connector vertices and pin those connector bits; its signed parity enforces equality or complement. All gate copies can be put on fresh vertices. Triangle parity realizes XOR with distinct local slot arcs, so the dyadic Pascal seam is also a tournament predicate circuit. Constants pin the unused comparisons. Thus with O(gates+wires) vertex slots, bounded deterministic Turing computations unrolled as local update circuits have unique legal completions for each input, or none if a prescribed acceptance test fails. The variable runtime remains what has to be controlled. The result concerns marked constraints, not recovery by ordinary Hamiltonian counts. It extends the [literal tape](https://github.com/eliottcassidy2000/math/commit/7f6987db0cc31f79d603cfa58488a23d3e5c4b75) and [FRACTRAN dictionary](https://github.com/eliottcassidy2000/math/commit/ea0ca6035588eef8ac41af54d87b8ca077ce14b0) by specifying the copy and logic predicates rather than only the stored bits.

## Lonely Runner: same clock, not merely same marginals
For k nonzero integer speed differences v_i, each good-time predicate ||v_i t||≥1/(k+1) is a closed union of intervals on R/Z. If their intersection is nonempty, it has a point at a breakpoint of one of the predicates, so sorted candidates (j±1/(k+1))/|v_i| suffice, O(Σ|v_i|) before deduplication. Sweep these endpoints keeping exact integer counts, registering starts before testing and ends after testing to retain isolated witnesses. Equivalently feed the modular multiplication predicates a *single copied clock t* and combine with the AND gates above. This turns the older [triple-phase reader](https://github.com/eliottcassidy2000/math/commit/3bc4fe27ed0a96794db567f4b582d49907d58b69) into an exact finite decision procedure per speed tuple. It is not a proof that all such instances are satisfiable.

The shared clock is necessary even in a three-row example: speeds 1,2,3 have pairwise margins at least 1/3 (witnesses 1/3, 1/2, 1/5 respectively for 12,13,23), but joint margin exactly 1/4, attained at t=1/4. By reflection restrict t to [0,1/2]; for common margin δ>1/4 speeds 1 and 2 require δ≤t≤(1−δ)/2, while 3 allows neither point of that interval: its first interval ends before 1/4, the next starts after 5/12. This locates the three-way seam, not a failure at the conjectured threshold.

## Paley counterpart
[Valuation-preserving Paley transport](https://github.com/eliottcassidy2000/math/commit/3afb696) and the Pascal seam treat opposite problems: the former first forgets internal shift information and repairs the observed correlation by averaging unit copies; the latter keeps the signed address through gluing and evaluates it only at the selected time. A correct rule in one view does not justify replacing a marked joint read by its averaged marginals. In the spike theorem the single queried statistic is selected explicitly, wt(Pb). In Lonely Runner the time mark keeps all predicates synchronized until they are intersected.

## Executable checks (Node or any modern JS engine)

```js

function wt(x){return x.toString(2).replaceAll('0','').length;}
const C=(j,k)=>(j&k)===k?1:0;
function rail(B){return Array.from({length:B.length},(_,j)=>B.reduce((v,t,k)=>v^(C(j,k)&t),0));}
function Bfrom(n,k,l=-1){return Array.from({length:n},(_,j)=>C(j,k)^(l>=0?C(j,l):0));}
function guard(B){return !B.some((x,i)=>x&&B[i+1]);}
function formula(n){const m=n>>1;
 let z=1+Math.ceil(n/2)+m*(m-1)/2+m;
 for(let b=1;b<m;b++)z+=2**(wt(b)-1)-1;
 if(n%2&&m)z+=m-2**wt(m-1);
 return z;
}
for(let n=1;n<=80;n++){
 let z=1;
 for(let i=0;i<n;i++){
  const a=guard(Bfrom(n,i));z+=+a;if(a!==(i%2===1||i===n-1))throw Error("one");
  for(let j=i+1;j<n;j++){
   const o=guard(Bfrom(n,i,j));z+=+o;let test;
   if(i%2&&j%2)test=true;
   else if(!(i%2))test=j===i+1;
   else{
    const a=i>>1,b=j>>1;
    test=(j===n-1)?(C(b-1,a)===0):((a&b)===a&&!!(a&(b&-b)));
   }
   if(o!==test)throw Error([n,i,j,o,test]);
  }
 }
 if(z!==formula(n))throw Error([n,z,formula(n)]);
}
for(let n=1;n<=9;n++)for(let mask=0;mask<1<<n;mask++)for(let h=1;h<=4;h++){
 const B=Array.from({length:n},(_,i)=>mask>>i&1),c=rail(B);let R=B.slice().reverse().concat(h);
 while(R.length>1)R=R.slice(1).map((x,i)=>Math.abs(x-R[i]));
 if((R[0]>1)!==(h-c.reduce((a,b)=>a+b,0)>1))throw Error("frontier");
}

```
