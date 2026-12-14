# The two-clock census for binary Ducci half-planes

**PROVED in the binary surrogate.** Extend [Weil's inverse temporal ring test](https://github.com/eliottcassidy2000/math/commit/d944c66fe3004c0a255357b5c3fc8b0115acbb42): keep both transient lengths, not only the eventual periods.

Let y be a binary time trace indexed by the nonnegative integers, T its forward shift, and set A=1+T. In a one-sided binary difference array the column at position j is necessarily A^j y. Conversely these columns always form a valid array because T(A^j y)=A^j y+A^(j+1)y. Thus there is a unique spatial half-line even when there is no ring.

## Count all compatible marked traces

Fix u,v≥0 and p,n≥1. Ask that time be periodic of period dividing p from time u, and the spatial sequence of *whole time columns* periodic of period dividing n from column v. Over F₂ put
```
P = X^u (X^p−1),
Q = (1+X)^v ((1+X)^n−1),
G = gcd(P,Q).
```
There are exactly 2^deg(G) such traces. The constraints are P(T)y=Q(T)y=0, hence equivalent by Bézout to G(T)y=0. A monic polynomial of degree d imposes a forward recurrence with d arbitrary initial bits, including the constant-polynomial case permitting only the zero trace. Exact preperiods and exact least periods are recoverable by finite differences in u,v and divisor Möbius inversion in p,n; use zero counts when a preperiod bound is negative. This counts marked traces, not orbits modulo either translation. It would be incorrect to divide by pn when a phase stabilizer exists.

The two transient factors have explicit multiplicity:
```
v_X(G)     = min(u, 2^v₂(n)),
v_(X+1)(G) = min(v, 2^v₂(p)).
```
These follow by writing p,n as an odd factor times a power of two and using the simple zeros of the odd exponent polynomials. All other factors encode the joint recurrent part. In particular if both period bounds are powers of two, there are **no** other factors and the count simplifies to 2^[min(u,n)+min(v,p)]. If both transients vanish, two pure dyadic clocks allow only the zero trace.

## Meaning of no ring

For an eventually periodic y, write its monic minimal annihilator as R=(X+1)^e R₀ with R₀(1)≠0. The *first* purely spatially periodic column is exactly e: R divides (1+X)^v((1+X)^n−1) iff v≥e and R₀ divides the second factor. The least eventual spatial period is the order of 1+X modulo R₀ (one if R₀=1). This keeps the nilpotent part that obstructs a ring at the marked origin; it does not erase it from the original half-line. For the pure time trace 001 repeated, the first step gives 011 repeated, and its spatial tail starts at column 1 and has period 3. For any nonzero purely dyadic time trace, the spatial recurrent tail is zero, but the nonzero transient may survive through many columns.

The distinction is between a finite ring, a half-line with an eventually periodic tail, and an actual prime gap row. Nothing here says that the third supplies the first two.

Replay: count all temporal words obeying each marked bound directly for 225 quadruples and compare to the polynomial count.
```js
const deg=x=>31-Math.clz32(x);
function gcd(a,b){while(b){let r=a;while(r&&deg(r)>=deg(b))r^=b<<(deg(r)-deg(b));a=b;b=r;}return a;}
const powA=k=>{let f=1;while(k--)f^=f<<1;return f;};
let checks=0;
for(let u=0;u<=2;u++)for(let v=0;v<=2;v++)for(let p=1;p<=5;p++)for(let n=1;n<=5;n++){
 let count=0;
 for(let mask=0;mask<1<<(u+p);mask++){
  let y=Array.from({length:u+p},(_,i)=>(mask>>i)&1);
  const step=y=>y.map((x,i)=>x^y[i+1<y.length?i+1:u]);
  for(let j=0;j<v;j++)y=step(y);
  let z=y;for(let j=0;j<n;j++)z=step(z);
  if(String(z)===String(y))count++;
 }
 if(count!==1<<deg(gcd(((1<<p)^1)<<u,powA(v+n)^powA(v))))throw Error('register');
 checks++;
}
console.log(checks);
```
