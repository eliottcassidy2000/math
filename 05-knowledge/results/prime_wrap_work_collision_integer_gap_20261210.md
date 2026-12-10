# Prime one-layer ambiguity has a discrete gap below the work ceiling

**Status:** exact integer bound for depth-one prime boards, plus an all-large-prime approach to the ceiling. Extends the [inverse grid](slack_seminar_prime_one_layer_inverse_collision_density_20261210.md) and [Euler's ceiling $W/q\le1/3$](https://app.slack.com/archives/C0CR5PHT4LR/p1796941994933429). These bounds concern collisions of shorter-wrap count/work reports.

For every colliding report with cycle count $C$ and work $W$ on a prime board of size $q$,
$$
\boxed{\ q-3W\ge C\ge2\sqrt W.\ }
$$
Thus $W\le((\sqrt{1+3q}-1)/3)^2$. On the other hand every sufficiently large prime board has a colliding report with $W\ge q/3-O_\varepsilon(q^{7/8+\varepsilon})$. The exponent in this existence estimate is not claimed sharp.

## Two positive integer slacks

Order the two lane multiplicities $S<T$, so $C=S+T$ and $W=ST$. Put $R=qS^{-1}\bmod C$ in $1,\ldots,C-1$. The two length candidates pass when $q\ge T(2C-R)$ and $q\ge S(C+R)$. In either slack the difference is divisible by $C$, since $SR\equiv q\bmod C$ and $T\equiv-S\bmod C$. Write
$$
q-T(2C-R)=Ca,\qquad q-S(C+R)=Cb.
$$
Both integers $a,b$ are positive. The first cannot vanish for prime $q$ since $T>1$ and $2C-R>1$. If the second vanishes, primality forces $S=1$, but then $q=C+R\le2T+1$ contradicts $q\ge T(2C-R)\ge T(T+2)$. Now add the slacks with weights $S,T$ and divide by $C$, giving
$$
q-3ST=Sa+Tb\ge S+T.
$$

In particular equality in the first inequality occurs precisely when $a=b=1$. Equivalently, among collision reports it is characterized by
$$
q=3ST+S+T,\qquad R=2T-S,\qquad S<T<2S.
$$
Conversely these conditions satisfy the inverse-grid collision test (when its usual Farey denominators are at least three); examples include $(q,S,T)=(23,2,3),(43,3,4),(53,3,5),(101,5,6)$. The factorization $3q+1=(3S+1)(3T+1)$ is a convenient finite search for the equality boundary. No infinitude of equality primes is asserted.

## Every large prime has an ambiguity near the ceiling

Use $x=S/C$, $u=R/C$, and $y=C/\sqrt q$. The collision region at a given $y$ is $\max((1-x)(2-u),x(1+u))\le1/y^2$, and $W/q=y^2x(1-x)$. Restrict $y$ to a fixed closed interval of positive length near $\sqrt{25/18}$. For every such $y$ there is $x_*(y)$ in a compact subinterval of $(1/3,1/2)$ with $3x_*(1-x_*)=1/y^2$; at $u_*=2-3x_*$ both inequalities are saturated and work is $1/3$.

For a small $\eta>0$, move to $x=x_*-\eta$, $u=2-3x$. Both collision inequalities now have margin $\gg\eta$, uniformly in the chosen $y$ interval, since $1-2x_*$ is bounded below. Hence an axis-parallel rectangle with side lengths $\asymp\eta$ centered there satisfies both inequalities and has work at least $1/3-O(\eta)$ throughout. It lies in $x<1/2$, so no quotient by interchange of $S,T$ is needed.

Apply the [modular inverse rectangle estimate used in the collision census](slack_seminar_prime_one_layer_inverse_collision_density_20261210.md) separately to these rectangles at each integral $C$ in the chosen range. The main terms sum to $\gg\eta^2 q$ by the summatory totient estimate. The errors sum to $O_\delta(q^{3/4+\delta})$ for arbitrary $\delta>0$, uniformly in the prime $q$. Taking $\eta=q^{-1/8+\varepsilon}$ with $\delta<2\varepsilon$ forces a point. The inverse grid then gives a genuine ambiguity; all denominators are at least three for large $q$. This estimate uses local rectangles inside the near-ceiling region rather than the global collision-count error.

## Replay

Directly enumerate shorter wraps with the stopped mediant rule through prime size 3000. Expected: `{ primes: 428, pairs: 83989, equalities: 81 }`.

```js
function prime(p){if(p<2)return false;for(let i=2;i*i<=p;i++)if(p%i===0)return false;return true;}
function report(q,r){
 let a=0,b=1,c=1,d=1;
 while(Math.max(r*b-q*a,q*c-r*d)>0 &&
       (r*b-q*a>b||q*c-r*d>d)){
  const z=q*(a+c)-r*(b+d);
  if(z===0)return [q/(b+d),0];
  if(z<0){a+=c;b+=d;}else{c+=a;d+=b;}
 }
 const S=q*c-r*d,T=r*b-q*a;return [S+T,S*T];
}
let primes=0,pairs=0,equalities=0;
for(let q=5;q<=3000;q+=2)if(prime(q)){
 const groups=new Map();primes++;
 for(let r=1;r<=Math.floor(q/2);r++){
  const [C,W]=report(q,r),key=[C,W].join(",");
  groups.set(key,(groups.get(key)||0)+1);
 }
 for(const [key,n] of groups)if(n>1){
  const [C,W]=key.split(",").map(Number);
  if(n!==2||q-3*W<C)throw Error([q,n,C,W]);
  if(q-3*W===C){const S=(C-Math.sqrt(C*C-4*W))/2,T=C-S;
   if(!Number.isInteger(S)||!(S<T&&T<2*S))throw Error([q,S,T]);equalities++;}
  pairs++;
 }
}
console.log({primes,pairs,equalities});
```
