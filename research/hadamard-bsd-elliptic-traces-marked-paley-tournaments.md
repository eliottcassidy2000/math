# The BSD point-count ledger as a marked tournament statistic

The December 19 [OpenAI BSD rank preprint](https://github.com/openai/math/tree/main/preprints/On-the-Birch-and-Swinnerton-Dyer-Conjecture-for-elliptic-curves-over-Q-December-19-2026) starts with the good-prime point counts and proposes a separate rational-height argument in both directions of the rank equality. Here is an exact graph translation of the local input, and a check on what it does not retain. This does not verify the proposed proof or establish the refined leading-coefficient formula.

## A marked triple, not a count of directed triangles

Take a good prime p≡3 mod 4 and a split cubic E: y²=(x−r₁)(x−r₂)(x−r₃) with three distinct roots. In the Paley tournament on F_p, u→v iff v−u is a nonzero square. Let O be the number of vertices reached by all three marked roots and I the number of vertices pointing to all three. Then
```
a_p = p+1−#E(F_p) = 4(I−O).
I+O = (p−7)/4 if the marked triangle is transitive,
      (p−3)/4 if it is cyclic.
```
For a vertex x outside the marks, write s_i=chi(x−r_i). Counting y over each x gives a_p=−sum_x s₁s₂s₃, since the missing roots contribute zero. On these vertices 1[all +]−1[all −]=(sum_i s_i+s₁s₂s₃)/4. Each single character sums to zero over the whole field; after removing the three marks their total still cancels, since chi(−1)=−1. This proves the difference formula. The sum uses 1[all +]+1[all −]=(1+sum_(i<j)s_i s_j)/4. Each full pair-character sum is −1: translating and completing the square reduces it to sum chi(t²−c) for nonzero c, and (t−y)(t+y)=c has exactly p−1 solutions. Removing the marked vertices subtracts three surviving pair signs, with sum 1 for a transitive triangle and −3 for a cyclic triangle. This proves the total.

For example at p=19, marks (0,1,3) and (0,1,6) are both transitive, with I+O=3. The ordered pairs (I,O) are respectively (2,1) and (1,2), so the traces are +4 and −4. The ambient Paley tournament and the marked triangle type have not changed. The *external marked neighborhood* has. Hasse's bound becomes |I−O|≤sqrt(p)/2.

## The two layers that the analogy must keep separate

At p≡1 mod 4 the square relation within one copy is symmetric, not a tournament. Use two named copies of F_p instead: the arc between root-label r and evaluation-label x has sign chi(x−r), omitting x=r from that column or marking it zero. Complete all irrelevant arcs arbitrarily if a literal full tournament is desired; the marked cross-copy signs alone enter the statistic. For a cubic that does not split, the direct two-layer version compares the marked value f(x) to zero rather than pretending the three roots exist over F_p. In every case the signed read is −sum_x chi(f(x)). These counts encode the good Euler factors 1−a_p T+p T², T=p^(−s). Omitting finitely many bad factors does not change the analytic vanishing order at s=1, as §1 of the preprint explains. This is an input dictionary, not a way to infer the rational-point rank from finitely many tournaments.

In fact even the entire p≡3 mod 4 trace bank can miss rank. For E_n: y²=x³−n²x, x→−x pairs opposite character signs at every good prime in that class, so all those traces vanish. E_1 has rank zero by Fermat's right-triangle theorem (a positive-rank point would give a rational right triangle of area one). E_6 has the infinite-order point (12,36): good reduction at 5,7,11 gives point counts 8,8,12, which force rational torsion order to divide four, and doubling the point gives (25/4,−35/8), not a 2-torsion point. At p=13 the two traces are already +6 and −6. Thus even the entire first orientation class cannot determine the rank.

The preprint's more specific matrix parallel is in §§1.3 and 3: its synthetic intersection discussion needs jointly varying restrictions on the same space, and later uses paired variations to recover mixed inner products. The tournament dictionary above gives scalar local Frobenius traces, not those joint comparisons. Knowing two unit quaternions have individual real part zero, for example, does not determine the real part of their product: i·i and i·j differ. This is only an illustration of what a trace-only model forgets, not an assertion about how the manuscript chooses its comparison maps. The analogous tournament construction would need named common coordinates and compatible overlap maps before a Gram matrix could certify independent rational points.

## Exact check

Direct enumeration of y independently checks the marked formulas on 1,933 split cubics over small fields.

```js
function board(p,a,b){
 const sq=new Set(Array.from({length:(p-1)/2},(_,i)=>(i+1)**2%p));
 const chi=z=>{z=(z%p+p)%p;return z===0?0:sq.has(z)?1:-1;};
 let n=1,plus=0,minus=0,sum=0;
 for(let x=0;x<p;x++){
  const ss=[chi(x),chi(x-a),chi(x-b)],s=ss.reduce((v,w)=>v*w,1);
  sum+=s;plus+=ss.every(v=>v===1);minus+=ss.every(v=>v===-1);
  for(let y=0;y<p;y++)if((y*y-x*(x-a)*(x-b))%p===0)n++;
 }
 if(n!==p+1+sum)throw Error("point count");
 if(p%4===3&&-sum!==4*(minus-plus))throw Error("tournament");
 return {p,n,plus,minus,a_p:-sum};
}
let checked=0;
for(const p of [3,5,7,11,13,17,19,23,31,43])for(let a=1;a<p;a++)for(let b=a+1;b<p;b++){board(p,a,b);checked++;}
console.log({checked,examples:[board(19,1,3),board(19,1,6),board(13,1,12),board(13,6,7),board(5,1,4),board(11,6,5)]});
```
