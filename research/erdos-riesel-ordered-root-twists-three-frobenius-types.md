# Three explicit rational twists realize all Prym Frobenius types at 7

The [rational ordered-root model](erdos-riesel-dihedral-prym-rational-model-paley-blindness.md) has rationally named reflection axes, hence a square Prym Euler factor. The [three arithmetic possibilities](shannon-riesel-prym-a2-polarization-and-frobenius-three-classes.md) can all be built on precisely that geometric curve, even at the same prime, by changing which axis is named over the field. This is about the arithmetic models of the free triple cover, not the Riesel conjecture or its complete marked rotation.

## Norm and trace construction

For any cubic étale Q-algebra A, take coordinates (x,v,z) with v in the trace-zero subspace A₀ and impose
```
Tr_A(v²)=6z²,           N_A(v)=2(x³+xz²).
```
Over an algebraic closure, A is three copies of the field. In its three coordinate roots, the trace condition on v and the two displayed equations are exactly the ordered-root equations. Changing the ordering conjugates the construction by the deck S₃. Thus X_A is a twist of the same smooth complete intersection. At a prime of good reduction where A is unramified, the new Frobenius differs from the original by the permutation of its three embeddings (up to inverse convention, which leaves its conjugacy class unchanged).

Write a_B and a_E for the base and elliptic traces of the untwisted model. The base eigenspace has sign action: odd permutations give the hyperelliptic involution on the discriminant quotient. The elliptic-square part has the two-dimensional standard representation on its axes tensored with H¹(E). One can see this without choosing a polarization: on the Prym the order-three rotation has no invariant vector, a reflection acts with one fixed and one negated axis, and the two reflection pullbacks give the rational isogeny. These operators are rational on the untwisted curve. Consequently
```
embedding permutation       twisted base trace       twisted Prym trace
identity                           a_B                      2a_E
transposition                     −a_B                       0
3-cycle                            a_B                     −a_E
```

The three rows can be prescribed **independently at every prime in any finite set of good primes**. Over each residue field pick a separable monic cubic with the desired factorization degrees (1+1+1, 1+2, or 3). Lift the three coefficients simultaneously by CRT. The resulting cubic is separable, its algebra is unramified at every chosen prime, and Frobenius has exactly the local factor permutation there. No claim of independent behavior at all primes at once is needed.

## Same curve geometrically, three different counts at 7

- A=Q³: write v=(a,b,−a−b), giving a²+ab+b²=3z² and −ab(a+b)=2(x³+xz²).
- A=Q×Q(√3): write v=(−2a,a+b√3), giving a²+b²=z² and −a(a²−3b²)=x³+xz².
- A=Q[θ]/(θ³−2): write v=aθ+bθ². The trace of v² is 12ab and its norm is 2a³+4b³. Thus 2ab=z² and a³+2b³=x³+xz².

At 7, the second algebra has a transposition since 3 is a nonsquare, and the third has a 3-cycle since 2 is not a cube. The untwisted base and elliptic traces are 2 and 3. The total genus-four traces therefore are 8, −2, −1, giving **0, 10, 9 rational points**. The Prym traces themselves are 6,0,−3. The same rotation geometry and dimension do not predict even the sign of its arithmetic contribution.

Direct verification counts affine points with z=1 and infinity with z=0,x=1. The latter normalization loses nothing: no geometric point has x=z=0, as it would have all three symmetric root coefficients zero.
```js
function census(p){const m=x=>(x%p+p)%p;const n=[0,0,0];for(let k=0;k<=p;k++){const x=k===p?1:k,z=k===p?0:1;const w=m(x**3+x*z*z);for(let a=0;a<p;a++)for(let b=0;b<p;b++){n[0]+=+(m(a*a+a*b+b*b-3*z*z)===0&&m(-a*b*(a+b)-2*w)===0);n[1]+=+(m(a*a+b*b-z*z)===0&&m(-a*(a*a-3*b*b)-w)===0);n[2]+=+(m(2*a*b-z*z)===0&&m(a**3+2*b**3-w)===0);}}return n}
if(census(7).join()!=="0,10,9")throw Error("the three twists at seven");
```
