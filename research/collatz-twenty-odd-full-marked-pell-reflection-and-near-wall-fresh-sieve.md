# Twenty-odd marked Pell partners and an exact near-wall reverse sieve

## Both incoming parents survive the reflection

In the [sharp second-cooling 29-inverse construction](https://github.com/eliottcassidy2000/math/blob/c74655fc7a8e139b36f6f024be985fb664aa43ac/research/collatz-twenty-odd-second-cooling-sharp-29-double-square.md), use
`D=20945872230`, `N=4837154307850`, `X=32768c`, `Y=9z`, where c is the chord root and z is the rival root. Let ε be the positive fundamental norm-one unit. The generalized Pell solver gives four reduced representatives, numbered 0 to 3 in the replay. Only reps 1 and 2 or their conjugates pass the marked divisions. Exactly:
```
rep  sign of Y   phases (k, c mod 2), modulo 49152
 1      +        (24081,0) (48657,1)
 1      -        (495,1) (25071,0)
 2      +        (494,1) (25070,0)
 2      -        (24082,0) (48658,1)
```
The two live representatives multiply to Nε; the dead pair obeys the same product identity. Thus for the live pair R,S, `S ε^(-1-k) = conjugate(R ε^k)`, or equivalently after marking one of the two cooling phases, `S_marked U^(-1-h) = conjugate(R_marked U^h)` for `U=ε^49152`. The marked phase pairs sum to 49151. This gives an exact reflection, not merely agreement modulo the small screen. The reflection preserves X and reverses Y, so it preserves c², z², the common parameter u, and the two heights. In particular it preserves both immediate parents 2y and (2y−1)/3, including which is used by the forward path. The two cooling types are preserved separately, not interchanged. Nothing here identifies the positive-index half of one presentation with the positive-index half of the other: the identity is on the full signed exponent line; positivity of the roots is handled by using their squares.

This is the twenty-odd analogue of the [fourteen-odd reflected repair](https://github.com/eliottcassidy2000/math/blob/5ff140cacc2fe7f88287e5df25cc55dc75a289ef/research/collatz-fourteen-odd-marked-reflection-and-sharp-mod11-read.md), limited here to the displayed length-29 word, not a classification across all possible length-29 words.

```python
from sympy.solvers.diophantine.diophantine import diop_DN
D,N,M=20945872230,4837154307850,589824
a,b=map(int,diop_DN(D,1)[0])
R=[tuple(map(int,z)) for z in diop_DN(D,N)]
assert [(x%M,y%M) for x,y in R]==[(232412,536039),(172124,98073),(211240,245109),(384448,412283)]
p,q=a%M,b%M
H={}
for i,(A,B) in enumerate(R):
 for s in [1,-1]:
  v=(A%M,s*B%M);x,y=v;hits=[]
  for k in range(49152):
   if x%32768==0 and y%9==0: hits.append((k,(x//32768)%2))
   x,y=(p*x+D*q*y)%M,(q*x+p*y)%M
  assert (x,y)==v
  if hits:H[i,s]=hits
assert H=={(1,1):[(24081,0),(48657,1)],(1,-1):[(495,1),(25071,0)],
           (2,1):[(494,1),(25070,0)],(2,-1):[(24082,0),(48658,1)]}
for i,j in [(0,3),(1,2)]:
 x,y=R[i];z,w=R[j]
 assert (x*z+D*y*w,x*w+y*z)==(N*a,N*b)
```

## A named landing near its own height wall

Take any positive forward shortcut orbit starting at n≥32768, and name a later landing w with `n ≤ w ≤ 33n/32`. A fresh source must take a genuinely different final edge into w. Read inverse words from the landing backwards, using E(z)=2z and O(z)=(2z−1)/3 when integral.

- If the forward incoming edge was even, a fresh join exists **at one step** iff w≡2 mod 3. In that case the source is already below n; otherwise there is no fresh join of any length.
- If it was odd, w≡2 mod 3 and every fresh inverse word must begin **EE**, since E(w)≡1 mod 3. Through length 12 the shortest fresh-to-smaller branches are exactly these disjoint cases:

| First length | Allowed residue of w |
|---:|---|
| 6 | 20 mod 81 |
| 9 | 410, 524, 695 mod 729 |
| 11 | 167, 248, 581, 1145, 1739, 1760, 1820, 1910, 1991 mod 2187 |

All other w≡2 mod 3 fail through length 12. The listed union is **5/81 of residue classes conditional on w≡2 mod 3**. It is not a density of actual late surviving trajectories or a bound for arbitrarily long reverse paths.

For the exact height test, a word of length l≤12 with r odd inverses has slope 2^l/3^r and additive error in [−(2^l−1)/3,0]. Under the forced EE, the largest slope below one is 2048/2187, and the smallest slope above one is 256/243; no slope is one. The two height margins at n≥32768 ensure that the endpoint is below n exactly when the slope is below one. All intervening heights are positive (each map is bounded below by 2z/3−1/3). Integrality for a word with r odd inverses depends only on w mod 3^r, and the DFS preserves compatibility of the same residue at every step. The three bands therefore give an exact small-depth filter on the [forward envelope](https://github.com/eliottcassidy2000/math/blob/b1aa47d46dc85e1442b5eebfc6cd258f6e4958fe/research/collatz-marked-first-drop-sharp-exponential-and-power-rate.md) at one named landing. They complement the [no-fresh-edge suffix count](https://github.com/eliottcassidy2000/math/blob/894d065c1fceff73756f7511467d73d0da72b415/research/heraclitus-collatz-late-landing-exact-no-fresh-edge-envelope.md). Applying the table to a specific Pell ensemble still requires counting its actual affine landing residues on the same parity words, not multiplying by 5/81 as if independent.

Three earlier distinctions: [the cooling atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-cooling-square-mark-versus-fresh-incoming-edge.md) keeps incoming ownership; [Pell reflection checks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pell-short-reflection-relations-and-disjoint-dyadic-banks.md) keep signed charts; [addressed fold audits](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fold-right-edge-preimages-and-addressed-bit-audits.md) keep the actual boundary position.

```js
const W=3**10, counts={};
for(let r=2;r<W;r+=3){
 const w=2*W+r; let hit=13;
 function visit(a,b,d,j){
  if(a<d){hit=Math.min(hit,j);return;}
  if(j===12)return;
  visit(2*a,2*b,d,j+1);
  if((2*(a*w+b)-d)%(3*d)===0)visit(2*a,2*b-d,3*d,j+1);
 }
 visit(4,0,1,2);
 const target=r%81===20?6:[410,524,695].includes(r%729)?9:
 [167,248,581,1145,1739,1760,1820,1910,1991].includes(r%2187)?11:13;
 if(hit!==target)throw Error([r,hit,target]);
 counts[hit]=(counts[hit]??0)+1;
}
if(counts[6]!==729||counts[9]!==243||counts[11]!==243||counts[13]!==18468)throw Error(JSON.stringify(counts));
```
