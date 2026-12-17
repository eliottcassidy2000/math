# The first two shifted-square marks on the 19-step expanding Collatz join do not glue

From the [adjacent expanding-reversal family](https://github.com/eliottcassidy2000/math/blob/e66656ee02d4c73865227aa789bd0a3a41f9bb2a/research/littlewood-collatz-growing-adjacent-first-merge-before-descent.md), take m=8. The odd start is x=256u−1, and at the reversal its landing is L=(3^9u−1)/32. The marked address is 3^9u≡449 mod 2048, equivalently L≡14 mod 64 once u is integral. [The separate square tests](https://github.com/eliottcassidy2000/math/blob/16f9cc8449a43a42d155d279da7265edf0b4c1db/research/heraclitus_collatz_expanding_adjacent_rail_fixed_shift_square_classification.md) realize x+2 and L+3 individually on infinitely many valid adjacent pre-drop joins. Here they are tested on the **same** parameter u.

## Every local test passes

Write x+2=a² and L+3=b². Then a²=256u+1, and 32b²=3^9 u+95.

* At 2, choose any u in the marked 2-adic class. The first radicand is 1 mod 8. The second is the integer L+3≡17 mod 64, hence a square in Z₂.
* At 3, take u=0 locally. The radicands are 1 and 95/32≡1 mod 3, hence both are squares in Z₃. The address modulus 2048 is a unit there.
* At any other prime the eliminated equation below has the integral solution (X,Y)=(100,11). Dividing by the powers of 2 and 3 in the definitions of X and Y and solving for u gives local integral values. The dyadic mark imposes no extra condition there. Over the reals, arbitrarily large positive u makes both radicands positive.

Thus these tests can never reject the pair of square marks place by place.

## The integral Pell orbits miss the required ternary sublattice

Eliminate u and put X=128b, Y=81a. The exact equation is
```
X² − 6Y² = 9274.
```
There is no integral solution with 9 dividing Y, much less with 81 dividing it. To see this, let ε=5+2√6. After multiplying by −1 if needed and by a suitable integer power of ε, any solution has α=X+Y√6 in [√9274, ε√9274). Its conjugate is 9274/α. Therefore 0≤Y<2√9274<193. Direct integer square testing leaves exactly (100,11) and (368,145). Modulo 9 the unit action is (X,Y)↦(5X+12Y,2X+5Y). The first orbit's Y coordinates are 2,3,1,7,6,8; the second has 1,3,2,8,6,7. Neither contains zero. Signs and negative powers cannot repair this exclusion, since the unit matrix is invertible.

So there are infinitely many valid instances of each individual mark but **no integral instance of both** at this m. The failure is in gluing integer marks, not in the local height checks or in the real expanding reversal. This does not say whether another m, another pair of shifts, or all candidate Collatz trajectories admit a smaller-source certificate.

## Exact replay

```js
const hits=[], lists=[];
for(let y=0;y<193;y++){
 const x=Math.trunc(Math.sqrt(9274+6*y*y));
 if(x*x!==9274+6*y*y)continue;
 hits.push([x,y]);let a=x%9,b=y%9,list=[];
 do{list.push(b);[a,b]=[(5*a+12*b)%9,(2*a+5*b)%9];}while(a!==x%9||b!==y%9);
 lists.push(list);
}
if(String(hits)!=="100,11,368,145"||lists.some(x=>x.length!==6||x.includes(0)))throw Error("orbit");
console.log({hits,lists});
```
