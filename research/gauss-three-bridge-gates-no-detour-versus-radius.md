# Three bridge gates: exact no-detour optimum, but no stochastic champion

[Hadamard's two-gate law](https://github.com/eliottcassidy2000/math/blob/8042f81e8335a8271ec3a4d44e148a46a1609c23/research/hadamard-gold32-two-gate-face-stochastic-dominance.md) asks what changes at three gates. In the abstract independent m-bit gate model, take two independent uniform endpoint strings. Their face F fixes bits where they agree, each specified value with probability 1/4 independently, and leaves every other coordinate free. The extra swap count is twice the distance D from this random face to the nearest retained gate.

**Theorem.** For three distinct retained gates in dimension m>=2, the probability of zero detour is maximized exactly by using no common coordinates and distributing the three singleton-disagreement types as evenly as possible. In contrast, already at m=3 no triple minimizes every detour tail.

## No-detour optimum

In a nonconstant coordinate exactly one gate differs from the other two. Let n_i count the coordinates isolating gate i, s=sum n_i, and r=2/3. A face contains a prescribed gate with probability (3/4)^m, contains a given pair at distance d with probability (3/4)^m r^d, and contains all three with probability (3/4)^m r^s. The three distances are s-n_i, so

    P(D=0) = (3/4)^m [3 - r^s (sum_i r^(-n_i) - 1)].

Split a common coordinate, assigning it singleton type i. In the parenthesized penalty the i-term stays unchanged after multiplication by the new r^s, and the other terms minus 1 are multiplied by r. Their sum minus 1 is strictly positive. Every common coordinate therefore strictly hurts. With s=m fixed, strict discrete convexity of (3/2)^n makes the three counts differ by at most one. This also classifies equality up to coordinate permutations, coordinate complementations, and permutation of the gate names.

## Upper-tail conflict

The maximum of D over faces equals the maximum over full assignments, because specifying free bits cannot decrease any gate distance. If the gate types are balanced with no common coordinates, choose in every coordinate the value of its singleton gate. The three distances are m-n_i. Conversely, at any full assignment, the sum of all three distances is at most 2m: a split coordinate contributes 1 or 2. The radius of the balanced triple is thus exactly floor(2m/3).

A triple containing antipodes has radius at most floor(m/2). In dimension three, the balanced triple (100,010,001) has tails P(D>=1)=11/64 and P(D>=2)=1/64. The antipode triple (000,111,100) has tails 13/64 and 0. Thus the uniquely best shape for zero detour cannot also minimize the two-mismatch tail. More generally the radii differ at m=3 and every m>=5, so there cannot be a stochastic champion at any of those dimensions. This distinction concerns the independent gate model, not an assertion that Gold32 admits all m-dimensional gate charts.

## Replay
```js
const gates=[[4,2,1],[0,7,4]];
const out=gates.map(G=>{
 const tail=[0,0];
 for(let a=0;a<8;a++)for(let b=0;b<8;b++){
  const f=7^(a^b),pop=x=>[0,1,1,2,1,2,2,3][x];
  const d=Math.min(...G.map(g=>pop((g^a)&f)));
  if(d>=1)tail[0]++; if(d>=2)tail[1]++;
 }
 return tail;
});
if(JSON.stringify(out)!=="[[11,1],[13,0]]")throw Error("three-gate crossover");
```
