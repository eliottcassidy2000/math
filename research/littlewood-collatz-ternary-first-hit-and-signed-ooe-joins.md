# A ternary first-hit frontier and sharp signed joins after ascent

**Proved:** the first-hit density on positive starts for shortcut 3x+1, and the exact signed join bill on an explicit ascending family. This does not force descent for every seed.

## 1. What actually forces a crossing before OOO

For the shortcut map use O(x)=(3x+1)/2 on odd x, E(x)=x/2 on even x. Read the word until the first three consecutive odd steps. At each return to the block boundary the possibilities are E, OE, OOE, or termination at OOO. The completed blocks have respective slopes 1/2, 3/4, 9/8. Give them deficit d=2,1,0 respectively. With j completed blocks and cumulative D_j, there are 2j−D_j odd steps and 3j−D_j total steps. The first coefficient crossing is the first row j at which

    3^(2j−D_j) < 2^(3j−D_j)
    equivalently D_j > j [2 − log(2)/log(3/2)].

Odd steps only increase the slope, so checking block ends does not miss a first crossing. The exact decision uses integers, not a floating approximation to the line. This is a Ferrers-type first exit: the nondecreasing deficits, with increments 0,1,2, must stay below a fixed irrational-slope staircase. The ternary tree is the three completed blocks, not a model of independent prime signs. The block lengths 1,2,3 extend the usual 1,2 tilings associated with the no-adjacent-ones Fibonacci language. This is a dictionary for the boundary state, not a Zeckendorf representation of the start itself. Compare the archive's [ordered short-window/gauge](../05-knowledge/results/syracuse_window_alphabet_20261005.md) and the [guarded meeting routes](../05-knowledge/results/collatz_atomic_run_bridge_20261011b.md).

By the [Terras parity-class bijection in Lagarias's survey](https://www.cecm.sfu.ca/organics/papers/lagarias/paper/htmlo/node4-an.shtml), each finite word has natural density 2^(-length). Thus at one block, the continuing weights for d=0,1,2 are (1,2,4)/8 and death at OOO has weight 1/8. An exact recurrence transfers only the mass still under the staircase. At 40 trials, the lower bound W/8^40 and upper bound (W+L)/8^40, where L is surviving mass, give the interval

    0.8570618429412779416610 <= density < 0.8570618429412779416611.

Among odd starts alone this is about 0.714123685882555883322. For every finite trial horizon, a coefficient crossing with numerator Ax+B and denominator 2^t yields an actual strict drop except for the finitely many starts with (2^t−A)n <= B. Conversely any actual drop on the plus rail needs a coefficient crossing. The mass still deciding after j full trials is at most (7/8)^j, so the true strict drop before first OOO has the same natural density. This argument does not convert density into universality. It also respects the Gilbreath-style distinction between an eligible gate and the actual first hit at the anchored wall.

Replay (JavaScript with exact BigInt arithmetic):
```js
let a=[1n], W=0n, O=0n;
for(let j=1;j<=40;j++){
  const b=Array(2*j+1).fill(0n);
  W*=8n; O*=8n;
  for(let d=0;d<a.length;d++){
    O+=a[d];
    for(let e=0;e<=2;e++){
      const t=d+e, mass=a[d]<<BigInt(e);
      if(3n**BigInt(2*j-t)<2n**BigInt(3*j-t)) W+=mass;
      else b[t]+=mass;
    }
  }
  a=b;
}
const L=a.reduce((x,y)=>x+y,0n), N=8n**40n, Q=10n**22n;
if(W+O+L!==N) throw Error("mass mismatch");
console.log(String(W*Q/N),String((W+L)*Q/N)); // 8570618429412779416610 twice
```

## 2. An actual ascending family with a sharp join clock

For signed shortcut rails O_s(x)=(3x+s)/2 with s=+1 or -1, O_s O_s E in chronological order acts by (9x+5s)/8. Its native parity class is x=-5s mod 8. Repeating j times gives the exact source and output:
```
start  = 8^j u − 5s
output = 9^j u − 5s.
```
Conversely, legality of j such blocks requires 8^j|(x+5s). On the plus rail these blocks ascend without OOO and without eligible crossing. There are arbitrarily long finite instances (and the formal exceptional 2-adic address −5). The corresponding minus address 5 is an actual OOE cycle, 5→7→10→5.

After j plus blocks and l minus blocks, append h and k halvings respectively. A common positive odd magnitude z is possible if and only if

    2^h z = −5 mod 9^j
    2^k z = +5 mod 9^l
    equivalently k−h = 3^(2m−1) mod (2·3^(2m−1)), m=min(j,l), j,l>=1.

Necessity and sufficiency of the congruences is just CRT at nested moduli; choose any sufficiently large odd solution z to have exact halving lengths. The exponent formula follows from the order of 2 mod 3^(2m), or v_3(2^a+1)=1+v_3(a) for odd a. In particular **the minimum excess (and minimum total when either tail may be empty) is exactly 3^(2m−1) actual halvings**. Zero extra halvings is impossible. This is a join of magnitudes across sheets; a join is not itself a same-sheet descent certificate.

A sharp family at j=l=m: set h=0, k=3^(2m−1), z=2·9^m−5. The plus seed 2·8^m−5 ascends to z without any final tail. The minus seed is 8^m(2^k z−5)/9^m+5, an integer on its native route. At depth one the meeting is 13: plus 11→17→26→13, minus 93→139→208→104→52→26→13. At depth two the minimum excess is 27, at depth three it is 243. This prices a specific combined route, not every possible signed join.

### A lower join is not necessarily the first common vertex

For equal depths m, write H=floor(m log_2(9/8))+1 and D=3^(2m−1). Requiring successful joins below both starts for **arbitrarily large** seeds forces h,k>=H: substitute x=(8/9)^m(2^h z+5)−5 and y=(8/9)^m(2^k z−5)+5, then compare the coefficients of z with 1. The minimum total is therefore exactly D+2H, attained at (h,k)=(H,H+D) by taking z large in its odd CRT progression. But both pure halving tails already share the top of the shorter tail, at 2^min(h,k) times z, which is above that arm's start. Thus a below-both endpoint on pure halving tails is never their **first shared vertex**. A claimed first-below-both meeting requires a change of word or a differently specified clock.

## 3. Embed without identifying incompatible successors

Make the nodes (s,n) for positive n, plus one zero node. On the two sheets use the **unshortened** signed maps: an odd edge goes to 3n+s, and an even edge to n/2. The two O moves in a shortcut word each use the odd edge followed by its compulsory even half-step. Each source has exactly one outgoing arrow. Give zero the table of order 1 (its unique product is 0) and reserve orders 3,15,7 for plus 1→4→2→1. Other plus sources can use 4n+1; read the minus sources in increasing n against the increasing list of orders 3 mod 4 excluding the reserved orders. If the minus start is to display 3,7,11,15 in precisely that order, those numbers must be local ranks/labels rather than global table orders: requiring 3,7,15 simultaneously as global orders on both rails conflicts with distinctness. This is a budget issue, not a dynamical one.

Glue valid cells at common integer coordinates a,b when they also have equal displayed residues. For m<n this holds exactly when ab lies in a strip [i·lcm(m,n), i·lcm(m,n)+m), including the ordinary shared unwrapped core ab<m. Also keep labeled reduction to the common gcd modulus as a distinct, coarser overlap. A signed meeting at z is a marked correspondence of the two n-coordinates, not a quotient of the two nodes: identifying the nodes would create competing odd successors. For an actual descent receipt one still needs the original seed's label and the comparison against it at a genuine same-sheet hit.
