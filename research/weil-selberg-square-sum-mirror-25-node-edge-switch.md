# The square-25 mirror connects the node-to-edge switch to the Selberg packet

Start with the archive’s [prime-doubling decoder](https://github.com/eliottcassidy2000/math/blob/8085d6ee35dc634ae06d65e1ab9d6aff50cd254b/05-knowledge/results/decoder_prime_square_20260925.md), [square-sum prehistory](https://github.com/eliottcassidy2000/math/blob/8085d6ee35dc634ae06d65e1ab9d6aff50cd254b/05-knowledge/results/ninja_pairs_square_sum_number_system_20261031.md), [first-42 backward-neighbor atlas](https://github.com/eliottcassidy2000/math/blob/8085d6ee35dc634ae06d65e1ab9d6aff50cd254b/research/first-42-mechanism-atlas-square-sum-collatz-projective.md), and [Pythagorean square-sum ports](https://github.com/eliottcassidy2000/math/blob/8085d6ee35dc634ae06d65e1ab9d6aff50cd254b/research/gilbreath-knight-chart-pythagorean-square-sum-ports.md). The new bridge is an actual common involution and a unique cutoff-coupled edge, not just equal-looking integers.

## The first twelve labels and the subsequent edge entries

In the loopless square-sum graph Q_N on 1 through N, the sum-25 layer pairs j with 25−j. Its twelve lower nodes 1,…,12 are a complete address set for the matching. No such edge yet exists at N=12. Starting at Q13, exactly one of these matching edges is born at each new node. The same twelve addresses determine all interior coefficients of a degree-25 anti-reciprocal polynomial, because coefficients at j and 25−j are negatives. Including the prescribed endpoints, the first twelve Newton sums recover those twelve free coefficients. In [Henriksson’s local Euler polynomial](https://hexagonmath.org/pdf/2612.03876v1), only the 1↔24 interior coefficient pair is nonzero for t≠0. The full matching is the **address chart** for reciprocal anti-symmetry, not a claim that all its coefficients are nonzero.

| larger node B | new sum-25 edge | retained mark |
|---:|:---:|:---|
| 13,14,15 | 12–13, 11–14, 10–15 | lower endpoints staying below the 25 cutoff under doubling in this odd-square bracket |
| 16,17,18 | 9–16, 8–17, 7–18 | lower endpoints cross back into the preceding bracket |

The last three vertices have just those single backward edges. In Q15 the unique Hamilton path has endpoint nodes 8 and 9; its end segments are 8–1–15 and 2–7–9. At 16 and 17 the new edges really extend the two old endpoint ports. At 18 the only new contact is at 7, which was interior. The would-be edge at sum 36 is 18–18 and forbidden. Thus Q18 has three leaves 16,17,18, and no Hamilton path. This is the exact distinction the node/edge language needs: a new node can be legal and its edge can still miss the needed port.

## {2,3,11} selects named ports

In the first two right-closed odd-square brackets (1,9] and (9,25], the positive integers with a nontrivial multiple strictly below the upper square are 2,3,4 and 10,11,12. The strictness only excludes the higher multiple 3·3=9, not 3 itself. For later brackets the old decoder proves doubling exceeds the upper boundary already for the smallest integer. The prime survivors are therefore exactly {2,3,11}, as in the archive.

The second triple is the translate by eight of the first. Under the sum-25 reflection its three members become the first three edge ports in reverse order, and 11 is the **only prime among those three lower addresses**, the edge 11–14 at Q14. Under the sum-9 reflection, 2,3,4 give 2–7, 3–6, 4–5. This explains where the doubling marks live in the actual graph. In particular the third post-switch attachment 7–18 reuses the far endpoint of the earlier marked edge 2–7; this does not make it a path endpoint at Q17.

## The packet turns exactly one matching edge into the off-line cut

Let the degree and cutoff exponent be D=25, the prime scale exponent be B, and the packet size exponent be A. Then a marked prime p~N^B times an unmarked 25th power is below N^D only for k ≲ N^((D−B)/25). Choose the **cutoff-coupled subfamily** A=D−B: the packet exponent equals the residual exponent of the cutoff. This is precisely the rule selecting an edge of the sum-D matching. Its model zero line is A/B. The conditions to lie to the right of 1/2 and to have the prescribed packet small at the paper’s weighted norm line 3/5 are
```text
1/2 < (25−B)/B < 3/5
    iff 125/8 < B < 50/3.
```
The unique integral B is 16. Therefore the only matching edge in this cutoff-coupled design passing both inequalities is **9–16**, exactly the first successful endpoint extension after Q15. The following 8–17 and 7–18 have slopes 8/17 and 7/18 below 1/2. The preceding 10–15 has slope 2/3 above the small-norm line. The 9–16 edge is literally the two squared legs of the primitive 3–4–5 triangle, and the cutoff is its squared hypotenuse. Thus 9+16=25 constrains the answer *when the packet is tied to its cutoff complement*. [The free-packet extension](https://github.com/eliottcassidy2000/math/blob/246cf7647191c30badddaa3b753ca12984c6ca74/research/henriksson-selberg25-constant-atlas-moving-packet-and-local-traces.md) deliberately drops that condition and has other packet exponents. This distinction explains both results without denying the connection.

## A sharp Pythagorean check beyond the first rung

For a primitive right triangle with a<b<c, setting (A,B,D)=(a²,b²,c²) always gives an actual square-sum edge. The preceding comparison selects those whose two legs obey `b²/2<a²<3 b²/5`. The first primitive triangle by hypotenuse is (3,4,5); the next is **(308,435,533)** with Euclid parameters (22,7). This is an exact finite gap, and infinitely many later primitive triangles lie in that ratio range by coprime opposite-parity rational approximants to the interior Euclid ratio (for example use even denominators that are twice odd primes and odd numerators). The computation does not assert a production of entire Selberg functions at those larger degrees: it transfers the marked graph edge and the two scale inequalities.

```js
const g=(a,b)=>b?g(b,a%b):a;
const out=[];
for(let m=2;m*m+1<=533;m++)for(let n=1;n<m;n++){
 if(m*m+n*n>533||!((m-n)&1)||g(m,n)!==1)continue;
 let a=m*m-n*n,b=2*m*n;if(a>b)[a,b]=[b,a];
 if(2*a*a>b*b&&5*a*a<3*b*b)out.push([a,b,m*m+n*n]);
}
if(String(out)!=="3,4,5,308,435,533")throw Error(out);
const Q=N=>Array.from({length:N+1},(_,i)=>i===0?[]:
 Array.from({length:N},(_,j)=>j+1).filter(j=>i!==j&&Number.isInteger(Math.sqrt(i+j))));
for(const [n,expected] of [[15,"8,9"],[16,"8,16"],[17,"16,17"],[18,"16,17,18"]]){
 const leaves=Q(n).flatMap((L,j)=>L.length===1?[j]:[]);
 if(String(leaves)!==expected)throw Error([n,leaves]);
}
```

This keeps the square-sum endpoint mark, the lower bracket's doubling mark, and the Euler coefficient sign in one common address chart. It does not identify different graph durations, turn graph adjacency into a zero-free condition, or address Dirichlet GRH.
