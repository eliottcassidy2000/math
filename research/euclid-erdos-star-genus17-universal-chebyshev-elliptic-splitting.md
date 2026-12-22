# Every saturated star genus-17 Jacobian splits into elliptic factors: Chebyshev and complementary cubic maps

2026-12-22. Extends Littlewood's character-ledger splitting of the star cover into 15 elliptic factors and a residual genus-two Jacobian, and his further split in the midpoint case. The residual factor splits for **every nondegenerate star**, not just the midpoint. The new maps are both degree three and their pullback differentials are independent.

## 1. Normal form for the residual genus-two factor
Use [the classified star](https://github.com/eliottcassidy2000/math/blob/303b3585213ffa0d9ab0d1f59d227591b1001124/research/euclid-erdos-five-site-quadratic-saturation-star-classification-matching-veto.md). Shift U so c1+c2+c3=0. Then the three central forms are U+c_i V, the fourth satisfies F4²+3U²=K V², K=(sum c_i²)/2. Let b=sqrt(K/3), so the degree-two map u=U/V has deck branch values ±b. Over a finite coefficient extension, choose the deck coordinate t with t²=(u-b)/(u+b).

The four phase fibers in u are infinity and c_i/2. Their squared deck coordinates are a0=1, a_i=(x_i-1)/(x_i+1) with x_i=c_i/(2b). We have sum x_i=0 and sum x_i²=3/2. Hence x_i are precisely the three roots of T3(x)-c, T3=4x³-3x, c=4x1x2x3; c≠±1 because the roots are distinct. The degree-five odd quotient of the full character is v²=constant·u0 product_i(u0-a_i) with u0=t². Apply the Mobius map x=(1+u0)/(1-u0). Its six branch points become ±1, infinity, x1,x2,x3. Thus over a finite extension and up to a nonzero fixed twist k it is
```
C: y²=k(x²-1)(4x³-3x-c).
```
In the midpoint case c=0, but the argument uses no midpoint assumption.

## 2. Two explicit complementary elliptic maps, all c
Write N=x²-1, T=4x³-3x, U=4x²-1, D=-x³+3x-2c. The first degree-three map is Chebyshev:
```
z1=T(x),   w1=U(x)y,
E1: w1²=k(z1²-1)(z1-c).
```
Indeed T²-1=N U². Pullback of dz1/w1 is 3dx/y.

The second, different cubic map is
```
z2=(c-x³)/(3N),   w2=D y/(3N²),
E2: w2²=-3k(4z2³-3z2-c).
```
To verify, put Q=c-x³. Direct expansion gives the polynomial identity
```
4 Q³ - 27 Q N² -27 c N³ = -(T-c) D².
```
Hence 4z2³-3z2-c=-(T-c)D²/(27N³). This proves the equation including the indispensable factor -3 in the twist. Differentiation gives dz2=xD dx/(3N²), so dz2/w2=x dx/y.

The maps are nonconstant rational maps of smooth projective curves and hence extend to morphisms. Both have degree three: their x-line rational maps have degree three and the target y-coordinate recovers the source y on the generic fiber. Their pullback differentials 3dx/y and x dx/y are a basis of H⁰(C,Ω), so the product of the two Jacobian pushforwards is an isogeny in characteristic zero. No assertion of integral direct-product splitting or rational points surviving isogeny is made.

Ignoring twists, the elliptic j-invariants are exactly
```
j1=64(c²+3)³/(1-c²)²,
j2=1728/(1-c²).
```
The midpoint c=0 gives j1=j2=1728; a generic star gives distinct j-values. The map C→E1 is ramified only at infinity, with ramification index three (the apparent Chebyshev critical points ±1/2 are canceled by the square root on E1). The second map has differential with an extra zero at x=0, as expected for the complementary differential direction.

## 3. Full star cover
The four independent squareclass radicands give a degree-16 multiquadratic cover, eight inertia-two branch fibers, genus 17. The character decomposition contributes six genus-one pair characters, four genus-two triple characters each splitting into two elliptic quotients via t→-t, and the full genus-three character splitting into one elliptic and the residual genus-two above. Now the latter splits too: **all 17 dimensions are elliptic up to isogeny over a finite coefficient extension for every star**. This is a statement about fixed-twist Jacobians. It does not undo the genus-17 Faltings obstruction to infinitely many rational points, or price any variable prime inventory. The analogous midpoint involution is merely one route to a split already forced generically by the Chebyshev cubic.

## 4. Archive routes
- [Chebyshev transport for paired elliptic tournament traces](https://github.com/eliottcassidy2000/math/commit/3850e51c94a127807d5be13b296ab578d352c31f) shows why the twist sign survives a cubic transport; the -3 here is essential.
- [Two-edge tournament probe of a split genus-two trace](https://github.com/eliottcassidy2000/abstract-structures/commit/03f46d8aad932301cd82c4e82a0636a43dee2b95) keeps the shared named address rather than multiplying marginal traces; here the two explicit pullback differentials span the shared genus-two fiber.
- [Degree-three elliptic theta block and Artin selector](https://github.com/eliottcassidy2000/math/commit/8946f0c0fff0f8b371a2a58b08524350bca1f566) distinguishes a genuine cubic cover from an abstract three-state representation. The present maps are genus-two to elliptic rather than elliptic isogenies, so the theta result is an analogy, not a proof of an absolute shtuka property.

## 5. Replay
61 exact polynomial identities and 2,018 finite-field trace comparisons (all p=5,...,97 prime, all nonsingular c, both twists); the genus-two trace equals the two elliptic traces including -3. The formulas prove the characteristic-zero statement beyond the finite checks.

```js
function add(a,b){let c=Array(Math.max(a.length,b.length)).fill(0n);for(let i=0;i<c.length;i++)c[i]=(a[i]||0n)+(b[i]||0n);return c}
function scale(a,s){return a.map(x=>x*s)}
function mul(a,b){let c=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];return c}
function pow(a,k){let c=[1n];while(k--)c=mul(c,a);return c}
let N=[-1n,0n,1n],T=[0n,-3n,0n,4n],U=[-1n,0n,4n],checks=0;
for(let c=-30n;c<=30n;c++){
 let Q=[c,0n,0n,-1n],D=[-2n*c,3n,0n,-1n],Tc=add(T,[-c]);
 let lhs=add(add(scale(pow(Q,3),4n),scale(mul(Q,pow(N,2)),-27n)),scale(pow(N,3),-27n*c));
 let rhs=scale(mul(Tc,pow(D,2)),-1n);
 if(add(lhs,scale(rhs,-1n)).some(x=>x!==0n))throw Error("second map");
 if(add(add(pow(T,2),[-1n]),scale(mul(N,pow(U,2)),-1n)).some(x=>x!==0n))throw Error("first map");
 checks++;
}return {checks};
```
```js
let checks=0;for(let p of [5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97]){let q=new Set(Array.from({length:p},(_,i)=>i*i%p));let chi=x=>{x=((x%p)+p)%p;return x===0?0:q.has(x)?1:-1};for(let c=0;c<p;c++){if(c===1||c===p-1)continue;for(let twist of [1,Array.from({length:p-1},(_,i)=>i+1).find(x=>chi(x)===-1)]){let C=0,E1=0,E2=0;for(let x=0;x<p;x++){C+=chi(twist*(x*x-1)*(4*x*x*x-3*x-c));E1+=chi(twist*(x*x-1)*(x-c));E2+=chi(-3*twist*(4*x*x*x-3*x-c))}if(C!==E1+E2)throw Error([p,c,twist,C,E1,E2]);checks++}}}return checks
```
