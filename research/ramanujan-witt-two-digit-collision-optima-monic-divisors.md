# Two-digit square-zero collision quotients as monic divisors

This extends the [optimal-ideal census](https://github.com/eliottcassidy2000/absolute-shtuka/blob/bee076583ce30b715714d5023b8f7eac27127b27/sources/witt-square-zero-top-quotient-sections-and-exact-ideal-count.md) from the p+1 example to every two-digit cluster. Let h=bp+a, with 1≤b<p and 0≤a<p. The symmetric square-zero ring is
```
A=K[x,y]/(x^p,y^(b+1),x^(a+1)y^b),
```
and the retained top line is x^a y^b. The optimal dimension is (a+1)(b+1). Put d=a+1, e=p−d, t=min(d,e), δ=|d−e|. Over F_q in characteristic p:

* If b=1 the number of distinct optimal ideals is **q^t**.
* If b=2 the exact number is **q^(2t−s)**, where s=max(0,ceil((t−δ)/2)).
* At every b the optimal ideals are in bijection with monic divisors of x^p of degree d over K[y]/y^(b+1) that reduce to x^d mod y.

For example h=11 at p=5 has optimal dimension six and exactly 125 distinct optimal ideals over F₅, not 625. These are named ideals, not a count of algebra isomorphism classes.

## The marked element forces freeness over the leading digit

Let C be any quotient in which x^a y^b is nonzero, and use the filtration by powers of (y). In each layer y^i C/y^(i+1)C, x^a y^i is nonzero, since multiplying by y^(b−i) would otherwise kill the mark. Each layer is cyclic over K[x] with x nilpotent, so has the independent first d powers of x on y^i. The dimension optimum forces every layer to have exactly that basis. Consequently the d·(b+1) monomials x^j y^i, j<d, i≤b form a basis for C and C is free of rank d over K[y]/y^(b+1).

There is one and only one expressed relation x^d=Σ_(j<d) c_j(y)x^j, with every c_j divisible by y. Its monic relation polynomial G generates the kernel of the polynomial presentation over this coefficient ring by monic division and the just-proved basis. The condition x^p=0 is precisely that G divides x^p. Conversely any such divisor gives a quotient by the basis theorem for monic division; the old relation x^d y^b=0 follows automatically and the marked top basis vector survives. The complementary factor Q is unique and monic of degree e, reducing to x^e. Hence counting factor pairs counts ideals without multiple representations.

## First and second jets

For b=1 write G=x^d+yA, Q=x^e+yC with deg A<d and deg C<e. The first-order equation is x^d C+x^e A=0. On the side of smaller degree one may choose an arbitrary polynomial U of degree <t, and the other correction is −x^δU. This gives q^t. When t=0 the only divisor is x^p and the same count applies.

For b=2 add y²B and y²D. The second-order equation is x^d D+x^e B=−AC. The image of the left-hand map on the indicated degree boxes is exactly the polynomials of degree <p divisible by x^t. Its kernel has dimension t. Since AC=−x^δU², solvability requires val_x(U)≥s, including the zero polynomial. This permits q^(t−s) first-order choices. Every such choice admits exactly q^t second-order solutions, proving the count. This quadratic cancellation is distinct from either the existence of a section or the dimensions of the original and quotient algebras.

```js

function count(p,d,b){
 let N=0;
 for(let j=0;j<p**(d*b);j++){
  let x=j; const G=Array.from({length:d+1},()=>Array(b+1).fill(0));G[d][0]=1;
  for(let h=1;h<=b;h++)for(let i=0;i<d;i++){G[i][h]=x%p;x=Math.floor(x/p);}
  const R=Array.from({length:p+1},()=>Array(b+1).fill(0));R[p][0]=1;
  for(let k=p;k>=d;k--)for(let i=0;i<d;i++)for(let u=0;u<=b;u++)for(let v=1;v+u<=b;v++)
    R[k-d+i][u+v]=(R[k-d+i][u+v]-R[k][u]*G[i][v]+p*p)%p;
  if(R.slice(0,d).every(row=>row.every(x=>!x)))N++;
 }
 return N;
}

for(const [p,d,b,n] of [[3,1,1,3],[3,2,1,3],[5,2,1,25],[3,1,2,9],[5,2,2,125],[5,3,2,125]])
 if(count(p,d,b)!==n)throw Error("count");
```

The [two-variable odd Witt corner](https://github.com/eliottcassidy2000/math/blob/ee7f6aae742b2fbec04b1f1508d6ef2911f8e3d0/research/ramanujan-witt-two-variable-corner-first-odd-step-exact.md) also turns quotient sizes into polynomial divisibility, but its coefficient ring is a field and it preserves a different corner. Here truncated coefficients and the order-two compatibility equation distinguish quotients of the same minimal dimension. These are symmetric-collision probes, not a common comparison extracted from Lean.
