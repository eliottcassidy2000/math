# A near-square read anywhere in the singleton bank is obstructed on a fixed endpoint twist

The [moving-factor Subspace Theorem bound](https://github.com/eliottcassidy2000/math/blob/36bd9e79c277efd1dc16bce740801c0bfed68496/research/collatz-endpoint-moving-factor-subspace-gap.md) gives a gap exponent 1/2 for the obligatory off-center 7544-or-7708 read. In fact the same exponent applies to **every factorization of every read at any of five phases: 6016 and 6192 at the pinned endpoints, and every full-strip offset (including center) at 7316, 7544 and 7708**. This includes the two reads at 7316 and both copies of whichever of 7544 and 7708 is required. No fixed factor formula is assumed.

Set X=4248v−895, E=803149, and P=(l/(4·2124))(X²−B), with l=y/4 and B=895²−8496c/l. Let A=sqrt(l/2124). In every listed phase A is irrational. On the fixed endpoint twist X²−DU²=E, a hypothetical infinite sequence with |a−b|≤X^(1/2−ε), ab=P, would give a rational plane relation for S=a+b by exactly the same [Subspace Theorem](https://annals.math.princeton.edu/1972/96-3/p06) argument: the forms S−AX, X−sqrt(D)U, X have product O(X^(−2ε)). Such a relation requires A∈Q(sqrt(D)), so D has to be the square class of 2124l. This conclusion requires no restriction on B besides being fixed; a finite set of possible offsets is handled by a finite union.

The five required twists cannot have rational endpoint points at all. For squarefree normalized D, the valuations of a rational U in the endpoint equation show U is integral whenever X is integral. At an odd prime p exactly dividing E, if p does not divide D then a solution needs D square modulo p; otherwise X,U would both be divisible by p. If p divides D then p divides X and the equation modulo p² requires −(E/p)/(D/p) square modulo p. The following local obstructions already suffice:

| Phase | Required squarefree D | Obstruction |
| --- | ---: | --- |
| 6016 | 5546 | D nonsquare mod 41 |
| 6192 | 2537 | D nonsquare mod 19 |
| 7316 | 31 | D nonsquare mod 19 |
| 7544 | 111274 | D nonsquare mod 19 |
| 7708 | 113693 | ramified at 41, −(E/41)/(D/41) nonsquare |

Thus the near-square failure for these reads occurs *before* one has to use the sign or square class of B. In particular even at the singleton endpoint B=E, where the quadratic gap-square obstruction would give zero instead of a negative number, the necessary twist does not exist. On a fixed endpoint twist and for each ε>0, all these reads have larger factor exceeding the product square root by >½ X^(1/2−ε) for all sufficiently large X. The numerical threshold still depends on the twist, and this does not rule out fixed fractional excess or varying twists. The same reasoning applies to every other phase whose square-root slope generates a quadratic field excluded by an endpoint norm test.

```js
const E=803149;
function squarefree(n){for(let p=2;p*p<=n;p++)while(n%(p*p)===0)n/=p*p;return n}
function mod(a,p){return (a%p+p)%p}
function isSquare(a,p){return Array.from({length:p},(_,i)=>i).some(i=>i*i%p===mod(a,p))}
for(const [y,D,p] of [[6016,5546,41],[6192,2537,19],[7316,31,19],[7544,111274,19],[7708,113693,41]]){
 if(D===1||D!==squarefree(2124*y/4)||E%p||E%(p*p)===0)throw Error('bad norm input');
 const residue=D%p===0?-(D/p)*(E/p):D;
 if(residue%p===0||isSquare(residue,p))throw Error('missing obstruction');
}
```
