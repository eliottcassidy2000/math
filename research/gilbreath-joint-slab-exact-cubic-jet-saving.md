# Two separated slabs can pay a cubic jet with exactly eight physical flips

A site n is empty or occupied. Toggling it contributes +W^n or −W^n respectively. The grade-j moment is the coefficient of (W−1)^j. Compare two disjoint slabs of the same width, with a common start board and common requested correction.

## Exact separation at grade three

For every integer t≥3 let L=57t+3, D=2048t^4, and use the slabs [0,L] and [D,D+L]. Request jet (0,0,0,M) with M=2D. The exact joint cost is eight distinct flips; either slab can realize the same jet on its own, but needs between (192M/L³) and 8t flips. Thus the saving is unbounded. All signs below coexist on the same start board.

Joint witness: set G=(W−1)(W²−1). Its four coefficients are ±1 on [0,3], its first two moments vanish, and its grade-two coefficient is 2. (W^D−1)G skips straight to grade three with coefficient 2D. Its two supports are disjoint. Physically, the left slab pays −2 at grade two and the right pays +2. Those cancel, but translating the right slab leaves +2D in grade three.

One-slab witness: sum W^(4+j)(W^(8t)−1)(W^(16t)−1)(W^(32t)−1) for 0≤j<t. Each term begins at grade three with coefficient 4096t³; all 8t addresses are different, none overlaps [0,3], and the largest is 57t+3. Use the same signs in the second slab relative to D. Translation leaves the requested jet unchanged. Install the site signs given by the joint and one-slab witnesses by putting occupied sites at the negative positions and empty sites at positive ones.

One-slab lower bound: the signed raw moments through degree two vanish and the raw cubic moment is 6M, also in local coordinates. On [0,L], the polynomial T_3(2x/L−1) has absolute value at most 1 and leading coefficient 32/L³. Its signed sum is 192M/L³, bounded by the support size. Since L≤58t, this exceeds 8 for t≥3.

Joint lower bound: suppose at most seven sites are flipped and both slabs participate. Let U_i,V_i be the signed raw local moments in each slab. Total mass zero and degree one zero give U_0+V_0=0 and U_1+V_1+D V_0=0. The local contribution has magnitude ≤7L<D, so V_0=U_0=0. Now degree two zero gives U_2+V_2+2D V_1=0, with local contribution ≤7L²<2D; hence V_1=U_1=0. A nonzero ±1 word on distinct sites with mass and first moment both zero needs at least four sites: two sites of opposite signs would have different addresses. Each slab therefore needs four. The one-slab lower bound already excludes solutions with all sites in one slab.

## First grade and higher grades

The effect already occurs at grade one. Take [0,2t], [t²,t²+2t], t≥3. A negative flip at 0 and a positive flip at t² give (0,t²) in two flips. Each individual slab has a compatible distinct-site witness from the t translates W^j(W^t−1), 1≤j≤t. A one-slab witness needs at least t flips, by testing the affine polynomial 2x/(2t)−1 in local coordinates. Grade zero cannot show strict savings when each slab is feasible alone: a signed mass M already forces and, if feasible, admits exactly |M| toggles.

Generally two separated copies of an order-r−1 stencil G exchange relative grade r−1 and deliver grade r with exact coefficient D·[G]_(r−1), while keeping lower grades zero. This repurposes the [consecutive-lag primitive lift](https://github.com/eliottcassidy2000/abstract-structures/blob/343c281bb75280ae570d0505d744c2e512eefb8f/concepts/guarded-computation/consecutive-lag-primitive-jet-lift.md): consecutive lags cancel the translation amplification to pay one unit, whereas a separated pair uses the amplification to pay a large digit. In a fractional fit, the corresponding capacity is a joint signed zonotope with shared lower-moment equations, not the sum of two sections obtained by making each slab individually neutral. In an existing board, search for the opposite signed copies before reserving slots, and account for the contribution at every higher grade still needed. This example controls the stated jets exactly with designed signs, not the full prescribed frozen decic vector or an actual prime tape.

## Exact replay

```js
function binom(n,k){let a=1n;for(let i=1n;i<=BigInt(k);i++)a=a*(n-i+1n)/i;return a}
function product(lags){let a=[[0n,1n]];for(const l of lags)a=a.flatMap(([n,s])=>[[n,-s],[n+l,s]]);return a}
function jet(a,k){if(new Set(a.map(x=>x[0])).size!==a.length)throw Error("duplicate position");return Array.from({length:k+1},(_,i)=>a.reduce((s,[n,e])=>s+e*binom(n,i),0n))}
function shift(a,d,e=1n){return a.map(([n,s])=>[n+d,s*e])}
for(let t=3n;t<=60n;t++){
 const L=57n*t+3n,D=2048n*t**4n,M=2n*D,G=product([1n,2n]),P=product([8n*t,16n*t,32n*t]),F=[];
 for(let j=0n;j<t;j++)F.push(...shift(P,4n+j));
 const J=[...shift(G,0n,-1n),...shift(G,D)];
 for(const a of [J,F,shift(F,D)])if(jet(a,3).join()!==[0n,0n,0n,M].join())throw Error("cubic jet");
 if(F.some(([n])=>n<4n||n>L)||D<=7n*L||2n*D<=7n*L*L||192n*M<=8n*L**3n)throw Error("bound");
 const d=t*t,p=product([t]),f=[];for(let j=1n;j<=t;j++)f.push(...shift(p,j));
 for(const a of [[[0n,-1n],[d,1n]],f,shift(f,d)])if(jet(a,1).join()!==[0n,d].join())throw Error("linear jet");
}
```
