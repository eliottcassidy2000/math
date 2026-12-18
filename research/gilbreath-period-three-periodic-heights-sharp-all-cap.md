# Period-three gate: the sharp cooling time is the height cap

Let the binary gate repeat 101 and let the integer odd heights also be 3-periodic. For any integer cap M≥2, all configurations cool in at most M double steps, and this is sharp. For M≥6 the only slowest triples in the moving frame are (0,M,1) and (M,0,1). This upgrades [Littlewood's finite upper census and all-height example](./littlewood-gilbreath-period-three-integer-cooling-witness.md). It does not assert the same bound for arbitrary nonperiodic heights, or for prime windows.

In the frame moving with the gate, the map is
```
F(x,y,z) = (|r(y)−r(z)|, |r(z)−r(x)|, |x−y|), r(a)=|a−1|.
```
It commutes with swapping the first two coordinates. Write m for the current maximum. If m≥2 then the first two outputs are ≤m−1; a plateau is possible only when the first two inputs are 0 and m.

## A plateau in the image is more constrained

Every image triple with a zero first or second coordinate has its third coordinate at least as large as its other nonzero candidate. Indeed if the first output is zero then r(y)=r(z), and the second output is |r(y)−r(x)|≤|y−x|, since r is 1-Lipschitz. The other case is symmetric. Thus a plateau state *in the image* has shape (0,m,m), up to swapping. Its next two iterates are (0,m−2,m) and (2,m−2,m−2).

Consequently an image triple of maximum m≥4 cools within m−1 steps. For m=4,5 check the finite base below. For m≥6, in a dropping step the next maximum is at most m−1; apply induction if it is ≥4, and use the bound of three iterations if it is ≤3. On a plateau, two steps give maximum m−2≥4, so induction costs at most 2+(m−2)−1=m−1. Any arbitrary input of cap M≥6 either drops on its first step, or goes to an image triple of maximum M, which settles in at most M−1 further steps. The finite check includes all M≤5.

## Who realizes equality?

An input reaching time M≥7 must plateau initially, and must have maximum M−1 after two steps; otherwise the image bound gives at most M−1 steps total. Up to swap the initial triple is (0,M,z). Write a=r(z). After one step it is (M−1−a, |a−1|, M), since a≤M−1. To have maximum M−1 at the next step, one of M−1−a or |a−1| must be 1 (the ungated difference is at most M−2, except z=1 already included). This yields z=1,3,M−1. For z=3 or M−1 the second image is (M−1,3,M−4) up to swap, dropping to maximum M−4 one step later; the image bound then rules out equality (also when M=7 and the remaining maximum is 3). For z=1, Littlewood's witness gives time exactly M. The finite base confirms the same equality list at M=6.

## Finite base

Every image triple of maximum ≤5 has a preimage with coordinates ≤7: if the original minimum is positive, translate it down to 1, which preserves F; the range is then exactly the largest pair-distance output. If the original minimum is 0, at least one of the three pair differences in F compares it to the maximum and is at least that maximum minus two. Thus the following checks cover the entire required image base.

```js
const F=([x,y,z])=>[Math.abs(Math.abs(y-1)-Math.abs(z-1)),
                    Math.abs(Math.abs(z-1)-Math.abs(x-1)),Math.abs(x-y)];
const top=v=>Math.max(...v);
function tau(a){let t=0;while(top(a)>1){a=F(a);if(++t>20)throw Error("base");}return t;}
for(let x=0;x<=7;x++)for(let y=0;y<=7;y++)for(let z=0;z<=7;z++){
 const A=[x,y,z],m=top(A),B=F(A),n=top(B);
 if(m<=6&&tau(A)>m)throw Error("cap bound");
 if(n<=3&&tau(B)>3)throw Error("small image");
 if(n>=4&&n<=5&&tau(B)>n-1)throw Error("image base");
 if(m===6&&tau(A)===6&&!(z===1&&Math.min(x,y)===0&&Math.max(x,y)===6))
  throw Error("exception at six");
}
```
