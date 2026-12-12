# Even quadratic all-prime marks have odd norm, and norm three is often optimal

In the [normalized positive rank-four slope model](./nemenyi_dyadic_quadratic_positive_rank_four_slope_classification_20261212.md), take an even squarefree radicand $m$ for which a self-dual comparison exists. **Every mark generating at the dyadic prime has odd squared trace norm.** Consequently there is no norm-two all-prime mark in any such field. Infinitely many even squarefree radicands have global all-prime minimum **exactly 3** (minimizing over all allowed slopes). This contrasts with [Euler's norm-one mark at $\sqrt2$](https://app.slack.com/archives/C0CR5PHT4LR/p1797043875429109).

## The dyadic parity constraint

Put $t=\sqrt m$. The different is $2t$ and the ring is $\mathbb Z[t]$. An integral section of a normalized lattice has the form $(x+yt,z+bt)/(2t)$ with integer coordinates. Its squared trace norm $H$ is an integer by self-duality and satisfies
\[
 x^2+z^2=m(2H-y^2-b^2).
\]
A dyadic generator has its first numerator a unit, so $x$ is odd; then $z$ is odd as well. The existence criterion forces every odd prime dividing $m$ to be $1\bmod4$, so $m\equiv2\bmod8$. Reducing the displayed equation first mod 4 forces exactly one of $y,b$ odd. Then reducing mod 8 gives $2H-y^2-b^2\equiv1\bmod4$, and hence $H$ odd. This uses only dyadic generation and the integral trace form, not a lower bound for all-prime heights.

## Infinitely many sharp norm-three cases

Choose odd $s\equiv3\bmod10$ and write $m=(s^2+1)/5$. When $m$ is squarefree, it is even with all odd prime factors $1\bmod4$. Use slope $\eta=s+t$ and mark
\[
 v=\frac{(1,s+t)}{2t}.
\]
The slope is isotropic because $(s+t)^2+1=2t(3t+s)$. The first numerator is a unit everywhere, so it handles the ramified and split tests. At an odd inert prime the second numerator is nonzero because its coefficient on $t$ is 1 and the quadratic polynomial for $t$ is irreducible; 2 is ramified here. The norm is $(1+s^2+m)/(2m)=3$.

Writing $s=10j+3$ gives $m=2(10j^2+6j+1)$. The polynomial in parentheses is odd, has discriminant $-4$, and has no fixed square factor (evaluate at zero). The classical quadratic squarefree-values theorem therefore supplies a positive density of $j$ with squarefree $m$; see the [primary squarefree-values paper's statement of Ricci's theorem](https://ora.ox.ac.uk/objects/uuid%3A3b384b81-e797-47e2-93f4-119b22885bd8/files/md7981a2ab74cfc3e84bc81578d2e10a7). The exceptional $m=c^2+1$ with odd $c$ are sparse: they require $s^2-5c^2=4$, and $(s+c\sqrt5)/2$ is a positive unit of norm one in $\mathbb Z[(1+\sqrt5)/2]$. There are only $O(\log S)$ such pairs for $s\le S$. For all other squarefree members of the family, norm one is ruled out by the normalized classification and norm two by the dyadic parity test. Thus 3 is the minimum. The first explicit example from this family without norm one is $m=34$ with $s=13$ and slope $13+\sqrt{34}$.

This concerns the fixed positive trace normalization and the genuine Frobenius quotient. It does not imply a height bound for an arbitrary comparison frame or an absolute-shtuka section.

```js
function sf(n){
 for(let p=2;p*p<=n;p++)if(n%p===0){n/=p;if(n%p===0)return false;}
 return true;
}
let good=0,first;
for(let s=3;s<=5000;s+=10){
 const m=(s*s+1)/5;
 if(!sf(m)||Number.isInteger(Math.sqrt(m-1)))continue;
 if(m%8!==2||(s*s+m+1)%(2*m)||(1+s*s+m)!==6*m)throw Error("identity");
 if(!good)first=m;good++;
}
if(first!==34||good<300)throw Error([first,good]);
```
