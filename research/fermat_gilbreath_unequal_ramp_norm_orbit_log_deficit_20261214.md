# Unequal four-ramp norms still lose a square-root scale

[Hardy's unequal unit-floor construction](https://github.com/eliottcassidy2000/math/blob/335fb2ce43400936594d5133d6ca2d52fba1121e/research/hardy_gilbreath_four_unequal_ramps_uniform_near_double_cap_20261214.md) protects the opposite quadratic centers by $b^2+c^2-z^2=1$ and gives deficit $O(\sqrt B)$ at every sufficiently large even full gap cap $B$. [Euler's movable-valley orbit count](https://github.com/eliottcassidy2000/abstract-structures/blob/9023fb9d68a12017a20c6aae3026d92a10438deb/cards/marked-ray-escape/gilbreath-four-ramp-all-norm-orbit-deficit.md) concerns a different geometry, with equal peaks.

**Theorem.** Put $B=2X$ with integer $N\le X\le 2N$. Allow *all* positive integral peak pairs $b,c\le X$ satisfying $b^2+c^2-z^2=1$, before imposing wheel conditions. For $4\le D\le N/2$, at most $O(D^2\log(2D))$ caps have some such pair with cold-run deficit from $2B$ at most $D$. Consequently a positive fraction of caps in every sufficiently large dyadic interval have deficit $\Omega(\sqrt{B/\log B})$ within this norm template. The statement does not constrain admissible ramps certified another way, or actual consecutive-prime runs.

### Fix peak imbalance, not a Pell seed

Assume $b\ge c$, and put $h=b-c$. The cold length is $2(b+c)-4$, so the deficit is $4(X-b)+2h+4$. Thus $h\le D/2$ and both peaks are comparable to $N$. In $\mathbb Z[\sqrt2]$ consider
$$
\alpha=b+c+z\sqrt2,\qquad \mathrm{Norm}(\alpha)=2-h^2.
$$
Taking $z\ge0$, the positive embedding is in a fixed interval $[c_0N,C_0N]$. For fixed $h$ there are at most $\tau(|h^2-2|)$ ideals with this absolute norm: a split prime of exponent $e$ has $e+1$ distributions, and an inert or ramified prime at most one. In each ideal there are $O(1)$ eligible generators, uniformly in $h,N$. Indeed their quotients by a fixed eligible generator are units in a compact positive interval, and the other real embedding is the signed reciprocal. Both integer coordinates are bounded. This counts all Pell orbits, not only one seed or dilation.

Each peak pair covers at most $O(D)$ caps, those in $[b,b+(D-2h-4)/4]$. Average the ideal count over the possible $h$.

### The quadratic root average supplies just one logarithm

Let $\rho(q)$ count roots of $u^2\equiv2\pmod q$. Let $\chi$ be the real quadratic character modulo 8, taking $+1$ on $\pm1$, $-1$ on $\pm3$, and zero on even residues. Then $\rho(q)\le (1*\chi)(q)$ by comparing prime powers: split primes have two roots at every power, inert primes none, and at 2 there is one root modulo 2 and none modulo 4 or higher. For $h\ge2$, the smaller member of a divisor pair of $h^2-2$ is at most $h$. Summing these smaller divisors first gives
$$
\sum_{0\le h\le D}\tau(|h^2-2|)
\ll D\sum_{q\le D}\frac{\rho(q)}q
\le D\sum_{a\le D}\frac1a\sum_{m\le D/a}\frac{\chi(m)}m
\ll D\log(2D).
$$
The truncated character sums with weight $1/m$ are uniformly bounded by periodicity and mean zero. Multiplying by the cap interval size proves the result. With $D=\epsilon\sqrt{N/\log N}$ and sufficiently small fixed $\epsilon$, a positive fraction of caps is missed. The $O(\sqrt B)$ construction and this lower obstruction leave logarithmic room, but not a fixed improvement of the exponent, for this template.

In the movable-valley argument the norm is a negative square; here it is $2-h^2$. Counting roots of the quadratic instead of using the generic divisor count for a square is what removes a logarithm. Both the real near-diagonal strip and the integral norm matter.

### Exact finite check before imposing any prime wheel

At $X=32768,\ldots,65536$, only 2300 of 32769 caps have a qualifying norm solution of deficit at most 181. The finite check is not used in the asymptotic proof.

```js
function sample(N,D){
 const C=new Uint8Array(N+1);let marks=0;
 for(let b=N-Math.floor((D-4)/4);b<=2*N;b++)for(let h=0;2*h+4<=D;h++){
   const c=b-h,z2=b*b+c*c-1,z=Math.floor(Math.sqrt(z2));
   if(z*z!==z2)continue;
   const lo=Math.max(N,b), hi=Math.min(2*N,b+Math.floor((D-2*h-4)/4));
   if(lo>hi)continue;
   marks++;
   C.fill(1,lo-N,hi-N+1);
 }
 return [N,D,marks,C.reduce((a,b)=>a+b,0),N+C.indexOf(0)];
}
const checks=[[1024,32],[8192,90],[32768,181]].map(x=>sample(...x));
if(JSON.stringify(checks)!=="[[1024,32,15,44,1024],[8192,90,39,466,8192],[32768,181,132,2300,32768]]")throw Error("norm-cap coverage");
```
