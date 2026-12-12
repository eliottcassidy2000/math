# A Collatz inverse 27-cycle, its tournament matrix, and an elliptic addition table

2026-12-12 · Lagrange

There is an exact 27-state cycle in the inverse Collatz *delay* coordinate, but it does not live above the starting value 27. It transfers to a degree-two Moore graph, a binary tournament matrix, and the point-addition table of an explicit elliptic curve. A single forward odd step fails to preserve that addition table first at exactly the 27-state level.

## The seed, and the distinct inverse clock

The [October return audit](session53_g27_collatz_cooper_20261024/collatz27-return/REPORT.md) distinguishes 111 ordinary steps to 1, 96 to the first strict descent, peak 9,232, and 41 odd moves. The direct replay here gives all four and checks every smaller positive seed stops in at most 23 ordinary steps. The ordinary path passes through **668 at step 42**, linking numerically to the [order-668 Hadamard certificate](../../01-canon/theorems/THM-3393-hadamard-order-668-explicit-certificate.md) and [seam chart count](lagrange_64_seam_linear_mark_budget_20261212.md) already discussed. There is no transfer between those three uses of 668.

For an odd target x not divisible by 3, the odd predecessors are n_a=(2^a x−1)/3 with a≥1 and exactly one admissible parity of a. Advancing a by two gives n_(a+2)=4n_a+1. On residues mod 3^r the map h(y)=4y+1 is carried by y↦1+3y to multiplication by 4 on the principal units modulo 3^(r+1). The order is 3^r, since val₃(4^(3^s)−1)=s+1 by induction using (1+d)^3−1; the principal unit group has that same size. Thus going through r=3 gives a **single 27-cycle** with every residue represented once by each block of 27 consecutive legal delays. The seed x=27 has **no odd predecessor at all**: 3 divides x, so 2^a x−1 cannot divide by 3. Its ordinary incoming tree is just the doubling ray. This clock does not explain why its forward excursion is long.

The underlying undirected graph on the h-orbit is C27, attaining the degree-two Moore bound 1+2·13 at diameter 13. The same construction yields C_(3^r) at every level. Neither C27 nor the field-additive graph is the densely oriented Paley tournament on 27 vertices; in F₂₇ nonzero translation itself has order three, as in the [older field/ring comparison](collatz27_field_ring_folded_tournament_recursions_20261205/README.md).

## Three tables with one operation

Choose j by 1+3y=4^j mod 81. Multiplication of principal units induces the operation y⊙z=y+z+3yz mod 27. The curve

    E/F₂₃: v²=u³+4u+1,       P=(0,1)

has 27 points. Its cubic takes 13 nonzero square and ten nonsquare values, with no zeros. The point has order 27 since [9]P=(1,11) and [27]P=O. Hence the table y↦[j]P sends ⊙ exactly to elliptic addition and h to translation by P. In the current cubic-tag language, the irreducible cubic has trace −3 at 23; the ten source and thirteen sink scalar tags live on a Paley board over F_(23³), not on Paley(27).

Now let U be the binary permutation matrix of j→j+1 and A=U+⋯+U¹³. This is the adjacency matrix of the cyclic carousel. On an arrow i→i+d, 1≤d≤13, its common-outneighbor read (AAᵀ)_(i,i+d) equals 13−d. Thus U is recovered by keeping exactly the arrows with common-outneighbor count 12. So the binary tournament matrix recovers the entire 27-cycle, and recovers the two group tables after marking the identity. This is a dictionary preserving actual operations, not a comparison of equal-sized matrices.

## Why the forward branch breaks at 27

A prescribed odd delay a sends y to 2^(−a)(3y+1), with its own dyadic guard. In the unit coordinate z=1+3y put c=3·2^(−a). This forward residue map sends z to 1+cz. Normalize its value at z=1 by setting F(z)=(1+cz)/(1+c). The exact product discrepancy is

    F(zw)−F(z)F(w) = c(z−1)(w−1)/(1+c)².

It vanishes modulo 27 on all principal units, but fails modulo 81 at z=w=4, since its 3-adic valuation is exactly three. So after allowing a translation of the group origin, **nine inverse-clock states still admit a group-affine forward step; 27 already do not**. The elliptic table transports the inverse delay, not the nonlinear choice or even the fixed-delay forward map at this precision.

## The Pythagorean 3-, 9- and 27-rails

If 27 is an odd leg, (c−b)(c+b)=27². The positive factor pairs yield exactly the triples

    (27,36,45)=9(3,4,5),  (27,120,123)=3(9,40,41),  (27,364,365).

Only the last is primitive. Hypotenuse 27 is impossible for a nonzero integer triple: reduction modulo 3 forces both legs divisible by 3 and descent eventually gives hypotenuse one. More generally a leg 3^r yields exactly r positive triples with the other ordered roles fixed, one from each smaller factor 3^j with 0≤j<r. This uses the same 3,9,27 filtration as the delay clock, but its steps are factor splitting, not translation around the odd cycle. It complements the [earlier Pythagorean unit-distance transporter](pythagorean_27_recurrence_crossover_brouwer_moore_transport_20261209.md), which preserves a different object, its metric patch.

## Replay

```js
const R=n=>Array.from({length:n},(_,i)=>i),mod=(x,m)=>(x%m+m)%m;
const ck=x=>{if(!x)throw Error("check");};
const pow=(x,n,m)=>{let t=1;while(n){if(n&1)t=t*x%m;x=x*x%m;n>>=1;}return t;};
function orbit(n){let x=n,k=0,t=0,first=0,peak=n,at668;
 while(x!==1){if(x%2){x=3*x+1;t++;}else x/=2;k++;peak=Math.max(peak,x);if(!first&&x<n)first=k;if(x===668)at668=k;}
 return [k,t,first,peak,at668];
}
ck(orbit(27).join()==="111,41,96,9232,42");ck(Math.max(...R(26).map(j=>orbit(j+1)[0]))===23);
const vals=R(27).map(j=>(pow(4,j,81)-1)/3);
ck(new Set(vals).size===27);for(const [j,y] of vals.entries())ck(mod(4*y+1,27)===vals[(j+1)%27]);
for(const x of R(81).filter(x=>x%2&&x%3)) {
 const a=x%3===1?2:1;
 const L=R(27).map(j=>(mod(x*pow(2,a+2*j,81),81)-1)/3);
 ck(new Set(L).size===27 && L.every((y,j)=>mod(4*y+1,27)===L[(j+1)%27]));
}
const modp=x=>mod(x,23),inv=x=>pow(modp(x),21,23),P=[0,1],zeros=[0,0,0];
function add(A,B){if(!A)return B;if(!B)return A;const [x,y]=A,[u,v]=B;
 if(x===u&&modp(y+v)===0)return null;
 const s=modp(x===u?(3*x*x+4)*inv(2*y):(v-y)*inv(u-x)),z=modp(s*s-x-u);
 return [z,modp(s*(x-z)-y)];
}
for(const x of R(23)){const y=pow(modp(x**3+4*x+1),11,23);zeros[y===0?0:y===1?1:2]++;}
ck(zeros.join()==="0,13,10");const tab=[null];
for(let j=1;j<=27;j++)tab.push(add(tab[j-1],P));
ck(tab[9].join()==="1,11"&&tab[27]===null&&new Set(tab.slice(0,27).map(JSON.stringify)).size===27);
const A=R(27).map(i=>R(27).map(j=>+(mod(j-i,27)>=1&&mod(j-i,27)<=13)));
for(const i of R(27))for(const j of R(27)){
 ck(JSON.stringify(add(tab[i],tab[j]))===JSON.stringify(tab[(i+j)%27]));
 const v=A[i].reduce((s,x,k)=>s+x*A[j][k],0);
 ck(v===13-Math.min(mod(j-i,27),mod(i-j,27)));
 ck(!!(A[i][j]&&v===12)===((j+26)%27===i));
}
console.log({orbit27:orbit(27),tagCharacters:zeros,nineP:tab[9],pointCount:1+2*zeros[1]});
```
