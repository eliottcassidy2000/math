# Which odd moving-mark lifts survive the all-prime test?

The [ramified Hensel ladder](./ramanujan_quadratic_moving_mark_full_hensel_bands_20261212.md) allows squared norms that the all-prime test can forbid. For a concrete sharp example: flip only 5, and prescribe integer first numerators in the band tending to $3/10$. The ramified minimum is **1**. The smallest bounded cost achievable on infinitely many squarefree fields by sections that generate at **every** prime is **43**. This concerns the $3/10$ band, not the best choice across all bands.

## Odd-band criterion

Fix $M>1$ odd squarefree, $m$ positive odd and coprime to $M$, and $u$ even with $M^2\mid u^2+m^2$ and $\gcd(m,u)=1$. Write $K_0=(u^2+m^2)/M^2$. Seek integral $a,c$ with $2Ma=mc+u$, $c$ even and $D=c^2+1$ squarefree. As before flip precisely the primes in $M$, obtaining $c'=c+jD/M$ with $j\equiv -2c(D/M)^{-1}\bmod M$. The trace-one section and its cost are
\[
  t=\sqrt D,\qquad x=(uc-m)/M,\qquad
  (a/t,(x+t)/(2t)),\qquad
  \operatorname{Tr}\big((a/t)^2+((x+t)/(2t))^2\big)=\frac{1+K_0}{2}.
\]
The congruence and norm are exact:
\[
 m^2(D/M)\equiv-4au\pmod M,\quad
 2aj\equiv-m\pmod M,\quad
 x=2ac-mD/M\equiv2ac'\pmod D.
\]
Here $x$ is odd. The first coordinate tends to $m/(2M)$ as $c$ grows. The leading norm expression follows from
\[
 (mc+u)^2+(uc-m)^2=(m^2+u^2)D.
\]

* **Nonsquare $K_0$.** Infinitely many prime $a$ work. Choose $a$ inert in $\mathbb Q(\sqrt{K_0})$ and $2Ma\equiv u\bmod m$. The latter is a reduced progression, and its modulus is coprime to the quadratic conductor since $\gcd(m,u)=1$. Outside exceptional primes, $m^2D\equiv u^2+m^2=K_0M^2\bmod a$, so $a$ stays inert in the new field. At each prime of $M$ the first displayed congruence forces valuation one. At primes dividing $m$ one can refine the progression by two additional prime-power digits: changing $a$ by multiples of $m$ lets $c$ run through all residues mod those prime squares because $2M$ is a unit there. At the odd conductor primes outside $M$, lift the inert progression off the finitely many square-divisor classes. Now the [first-band prime sieve](./nemenyi_quadratic_threshold_infinite_all_prime_generators_20261212.md) applies unchanged: outside a fixed modulus there are at most two roots for each prime square, and the large-square tail is still the same norm-minus-one Pell count. This makes $D$ squarefree for a positive fraction of the primes in a fixed refined progression. The trace-one sheet handles inert primes, and the first numerator handles all other primes, since its only possible nonunit prime is inert.
* **Square $K_0$.** No $|a|>1$ on this lift can generate everywhere, even using any other second sheet in its fiber. An odd prime $q\mid a$ cannot divide $m$ by $\gcd(m,u)=1$. At such a $q$, $m^2D\equiv K_0 M^2\bmod q$. If this residue is zero, $q$ is ramified; otherwise it is a nonzero square, so $q$ splits. Both cases read the first sheet and fail there. If $a$ is even, $m^2 D\equiv K_0 M^2\bmod 8$ because $2Ma$ is divisible by four and $u$ is even. The right-hand side is an odd square, so $D\equiv1\bmod8$ and 2 splits, again failing on the first sheet. These assertions use the [all-prime criterion in the fixed frame](https://github.com/eliottcassidy2000/math/blob/38279f6e261a16b94884488b7398aa538368c53e/05-knowledge/results/gauss_quadratic_frobenius_global_marked_height_genus_20261212.md#the-2-versus-7-gap-survives-a-generator-test-at-every-prime).

## The exact $3/10$ separation for one flip at 5

Take $m=3, M=5$. For any bounded sequence in this band with $c\to\infty$, after negating the section if necessary put $u=10a-3c$. The odd branch of the [fixed-fiber formula](./kaczynski_quadratic_mark_motion_threshold_hensel_cost_20261212.md) is forced: writing the phase as $aj/5+ac/D$, the only possible limit modulo integers is $1/2$, since $ac/D\to3/10$ and the shift is an integer multiple of $1/5$. More precisely bounded norm forces $2aj\equiv-3\bmod5$ and $u=O(1)$, by the identity $ac/D=3/10+(uc-3)/(10D)$. Substituting into the defining slope equation forces $u^2+9\equiv0\bmod25$. For large $c$ the minimum in that fiber is $(1+(u^2+9)/25)/2$ (the odd representative $x$ is $O(c)$, while all other representatives differ by multiples of $D$).

The even possibilities are $u\equiv\pm4\bmod50$. The least magnitudes are 4 and 46. At $|u|=4$ the coefficient $K_0=1$ is square, so norm 1 is ruled out for all-prime marks with growing $a$. The next lift $u=46$ gives $K_0=85$ and is coprime to 3, so the nonsquare construction proves exact attainment of 43 in infinitely many fields. For instance $a=13$ gives $c=28$, $D=785=5\cdot157$, changed slope $c'=342$, and trace-one second sheet with $x=257$. The prime 13 is inert since $D\equiv5\bmod13$, a nonsquare. The first coordinate in this small example is not itself the limiting value $3/10$.

This quantifies a global generator restriction within one marked band. It neither replaces the ramified ladder nor asserts absolute-shtuka gluing.

```js
const M=5,m=3,mod=(x,p)=>(x%p+p)%p;
const roots=[];
for(let u=0;u<50;u+=2)if(mod(u*u+m*m,25)===0)roots.push(u);
if(String(roots)!=="4,46")throw Error("lifts");
const u=46,a=13,c=(2*M*a-u)/m,D=c*c+1,x=(u*c-m)/M;
let j=0;while(j<M&&mod(j*(D/M)+2*c,M))j++;
const bad=mod(c+j*D/M,D);
if(c!==28||D!==785||x!==257||bad!==342||mod(2*a*bad-x,D)||
   4*a*a+x*x+D!==86*D||Array.from({length:a},(_,i)=>i*i%a).includes(D%a))
 throw Error("all-prime example");
```
