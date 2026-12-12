# A gap repairs the square ladder by a matched Pell core

**Proved.** Complete parametrization of two positive blocks of consecutive integer squares, of lengths r+1 and r, with an arbitrary positive number g of omitted bases between them. This is separate from [the touching-power obstruction](https://github.com/eliottcassidy2000/math/commit/b21a4f8cfa7b63f03aeb19d39eb18c6cde02cae9), [Felten–Müller-Stach's all-degree no-touch theorem](https://doi.org/10.4171/EM/284) and [the older touching 3:1 Pell branch](https://github.com/eliottcassidy2000/math/commit/70250fa1a08a2f581d72dec58bcf2d972b84f72c).

Put X at the last base of the larger block. The two blocks are

    X−r,…,X    and    X+g+1,…,X+g+r.

The reflected-pair sum of differences of first powers is A=r(r+1+g), hence the linear equation has center X=A. For squares the same model yields

    X² = 2 A X + g A.

Indeed each difference (X+g+j)²−(X−j)² factors as (g+2j)(2X+g). Summing gives A(2X+g), which must equal the unmatched X².

## Every gapped square solution

Choose any positive integer b for which b(b+1)r(r+1) is a perfect square. Then set

    S = √[b(b+1)r(r+1)],
    δ = br+S,        g = b+2δ,
    X = 2r(r+1+g)+δ.

These give every solution for g>0, with a unique b for each solution when r is fixed.

**Proof.** Write X=2A+δ in the square equation. It becomes δ²=A(g−2δ), hence δ>0 and b=g−2δ>0 for every positive-gap solution. Substituting g=b+2δ and completing the square gives

    (δ−br)² = b(b+1)r(r+1).

The negative square-root choice gives δ<0 because S>br, so the parametrization is forced. Conversely the displayed substitutions reverse exactly, and X>r makes both blocks positive. This is a two-way classification, not just a Pell-generated subfamily.

The condition is that b(b+1) and r(r+1) have the **same squarefree part** D. Equivalently, after writing each product as D times a square, their doubled-and-shifted roots are two integral points of the same Pell equation x²−D y²=1 with x odd and y even. Therefore gap choice is controlled by a common Pell core, rather than by an analogy with a Euclidean picture. For fixed r, g is strictly increasing with b, so the smallest admissible b gives the smallest positive gap. For fixed g the admissible r are finite; in fact b≥1 and S≥√(2r(r+1)) give g≥2r+1+2√(2r(r+1)).

There is always a solution: take b=r. Then

    g=r(4r+3),       X=r(2r+1)(4r+3).

For r=1 this gives 20²+21²=29² (positive gap 7). For r=2 it gives 108²+109²+110²=133²+134² (gap 22). Here b=r is the first admissible b in both cases; for larger r, an earlier Pell point can give a smaller gap. The g=0 family remains distinct: X=2r(r+1) for every r.

**Geometric use.** At g=0 the unmatched center and two legs determine the square sum without an extra condition. Moving one leg away by g leaves behind the positive residual b=g−2δ, and the equality is a square test on the product of two staircase triangle pairs. The two axes now really interact through one shared squarefree class. This is an exact bridge from the staircase boundary to Pell geometry, not a claim about cubic or quartic balances.

## Exact replay

Independently tests the quadratic discriminant and the b-parametrization on 60,000 length-gap pairs; for the 17 successes it checks the original square sums as well. Also checks the diagonal family b=r through r=100.

```js
const sq=x=>{const y=Math.floor(Math.sqrt(x));return y*y===x?y:null;};
let possible=0, checks=0;
for(let r=1;r<=100;r++){
 const R=r*(r+1), B=new Map();
 for(let b=1;b<=600;b++){const S=sq(b*(b+1)*R);if(S!==null){const z=b*r+S,g=b+2*z;if(g<=600)B.set(g,z);}}
 for(let g=1;g<=600;g++){
  const A=r*(r+1+g),y=sq(A*(A+g));
  if((y===null)!==!B.has(g))throw Error([r,g,y]);
  if(y!==null){
   const d=y-A,X=A+y;if(d!==B.get(g))throw Error("parameter");
   let a=X**2,z=0;for(let j=1;j<=r;j++){a+=(X-j)**2;z+=(X+g+j)**2;}
   if(a!==z)throw Error("sums");possible++;
  }
  checks++;
 }
 const g=4*r*r+3*r;const X=r*(2*r+1)*(4*r+3),A=r*(r+1+g);
 if(X*X!==2*A*X+g*A)throw Error("diagonal");
}
console.log({checks,possible});
```
