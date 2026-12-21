# Thirteen-step inverse fibers sharpen the near-critical Collatz bound

[Shannon's one-fiber coefficient](https://github.com/eliottcassidy2000/math/blob/921070423677c9778279745e799caab855c7b8e1/research/shannon-collatz-critical-prefix-one-inverse-fiber.md) and [Lagrange's sibling sieve](https://github.com/eliottcassidy2000/math/blob/003fe3d69e505543ecd7cfeb35034dba5954413b/research/lagrange-principia-collatz-reciprocal-growth-sibling-sieve.md) keep the odd successor as a mark. Use any fixed number r of successors instead. A finite exact computation gives this bound before a repeat:
```
log(x_T/x_0) ≤ s_T log 3 − T log 2 + c_r log T + O_r(1),
```
where T counts shortcut steps, s_T counts odd steps, and logarithms are natural. The exact coefficient from the thirteen-step relaxation is **c_13=316656989/12884901888 < .024576**, versus c_1=3/32=.09375. A nonrepeating orbit therefore cannot have T−s_T log₂3 exceed c_13 log₂ T by an unbounded margin. This forces eventual periodicity under that prefix condition, not entry into the trivial cycle or a proof that any particular orbit develops such a deficit.

## Count the minimal representatives, not just an excluded class

Let Ω be the positive odd integers coprime to 3. The accelerated odd map F sends every positive odd input into Ω. For a fixed r let C_r be the set of smallest Ω-preimages of each endpoint z∈Ω under F^r. These integers represent distinct endpoints. In a nonrepeating forward segment, all but the last r odd inputs have distinct r-step endpoints *within that segment*; and, ignoring the very first odd input, are in Ω. Replacing each remaining input by the corresponding representative can only increase the sum of reciprocals. The finitely many discarded inputs contribute O_r(1).

For an endpoint in Ω, one permissible inverse exponent is at most 4: use the parity that makes 2^a z=1 mod 3, with a=1 or 2; if the predecessor is a multiple of 3, add two to a and the new predecessor is coprime to 3. Thus a feasible r-step word uses total halving count at most 4r. For a word with total S and carry C the start is (2^S z−C)/3^r, and
```
0 ≤ C/2^S ≤ Σ_(d=1)^r 3^(d−1)/2^d = (3/2)^r−1.
```
When z is sufficiently large in terms of r, a smaller S always gives a smaller start, irrespective of carry, and at the smallest S the largest C wins. Feasibility with starting point in Ω is decided by z mod 3^(r+1), with z odd. For each such fixed residue the winner is one word for all sufficiently large z. Its starting points form one progression with step 6·2^S when the endpoint advances by 2·3^(r+1). Progressions from distinct endpoint classes cannot intersect because F^r is a function. Therefore the exact natural density of C_r is δ_r=Σ 1/(6·2^S), summing once per Ω endpoint class. Each fixed progression has reciprocal sum equal to its density times log X plus O_r(1), and inversion of its aggregate counting function gives the same log coefficient when taking the first T representatives. The factor 1/3 in log(1+1/(3x))≤1/(3x) proves c_r=δ_r/3.

## Exact recurrence and verification

Write V_r(z) for the least S at depth r. For z a unit modulo 3^(r+1), test a≤4r with 2^a z≡1 mod 3 and q=(2^a z−1)/3 nonzero modulo 3. Then
```
V_r(z)= min_a [a+V_(r−1)(q mod 3^r)],       V_0=0.
```
In the implementation reduce 2^a z modulo 3^(r+1) before dividing by three. Larger individual exponents need not be searched because a feasible total ≤4r exists. The DP computes only the minimum total, not the tiebreak carry, which is unnecessary for density but is needed if one wants the named representative itself.

| r | Exact c_r |
|---:|---:|
| 1 | 3/32 |
| 2 | 61/768 |
| 3 | 419/6144 |
| 7 | 133481/3145728 |
| 11 | 23457119/805306368 |
| 13 | 316656989/12884901888 |

```js
let prev=new Uint8Array(3);
const g=(a,b)=>b?g(b,a%b):a;
let answer=[];
for(let r=1;r<=13;r++){
 const P=3**(r+1),cur=new Uint8Array(P),count=new Uint32Array(4*r+1),pow=[1];
 for(let a=1;a<=4*r;a++)pow[a]=2*pow[a-1]%P;
 for(let z=1;z<P;z++)if(z%3){
  let v=4*r;
  for(let a=z%3===2?1:2;a<=v;a+=2){
   const q=((pow[a]*z)%P-1)/3;
   if(q%3)v=Math.min(v,a+prev[q]);
  }
  count[v]++;cur[z]=v;
 }
 prev=cur;
 const S=count.findLastIndex(x=>x>0);
 let U=0n;for(let j=0;j<=S;j++)U+=BigInt(count[j])<<BigInt(S-j);
 const V=18n<<BigInt(S),d=g(U,V);answer.push([String(U/d),String(V/d)]);
}
if(answer[12].join()!=="316656989,12884901888")throw answer;
```

For every r the coefficient is sharp for the relaxation that permits independently selecting one Ω-input per distinct depth-r endpoint: select the smallest representatives. This does not claim an orbit realizes those selections. The sets C_(r+1) are nested in C_r (a smaller competitor at depth r remains a competitor one step later). Showing δ_r→0 would reduce the coefficient to an arbitrarily small fixed constant; the calculation is not a proof of that limit or of an O(1) bound with r growing.

## Archive transfers

The [Principia inverse-fiber route](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md#stationary-inverse-fiber-extinction) uses named minima for a different purpose: here the actual forward list of distinct endpoint names makes an unconditional reciprocal budget, not an all-seed eventual competitor. [C07, the same-address budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) keeps the carry until the slope comparison is safe. [Five-fiber counting](https://github.com/eliottcassidy2000/math/blob/d91b0ee379d8c80bd852c90eaf281514ed29ec3d/research/weil-principia-collatz-five-fiber-census-and-eight-extra-jump.md) counts fixed total fibers; here the objective minimizes the total first, so multiplicity and minimum cost are separate. The [Ye–Zhang named precision slots](https://github.com/eliottcassidy2000/math/blob/dcfb70d0271f4ffcb2a450b107e5088f7631b7f0/research/weil-ye-zhang-log-derivative-ghost-digit-budget.md) supply the shared idea of changing precision across stages while keeping the residue class tied to its actual stage.
