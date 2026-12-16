# The first smaller aperture costs three extra reads; non-symmetric quadratic lifts still cost superlinear stock

On the widened centered Collatz comparison board, consider distance 8h for the ten-bit absolute incidence code. The full-palette optimum is 37h. With fewer than 40h reads the sharp leading square-radius constant is still sqrt(336/11). At **exactly 40h** reads the sharp smaller constant is **sqrt(3024/121)**, about 4.999. This tightens the [40-cell witness at slope 3276/121](https://github.com/eliottcassidy2000/math/blob/d7d29a4b663f4019cee1c9282b6c16bc4b82c178/research/heraclitus_collatz_widened_aperture_three_extra_reads_20261216.md). As in the [full-palette slope theorem](https://github.com/eliottcassidy2000/math/blob/a7837e931d99f55758b5f5b6f7929f757287c343/research/collatz-full-widened-palette-sharp-square-root-constants.md), these are asymptotic coefficients: any larger fixed coefficient is realized by sufficiently large roots after sufficient widening.

## Pricing the smaller aperture

Sweep the first occurrence of each flip mask by the centered strip ordering. Before slope 336/11, a rational ten-cut certificate charges each available mask at most one and has total cut weight five, forcing n≥40h. Before slope 3024/121, a second certificate has total cut weight 31/6, forcing n≥(124/3)h>40h. At slope 3024/121 a 40-row multiset has distance 8. Replicate its mask multiplicities h times, and use the common [widened square-root product lift](https://github.com/eliottcassidy2000/math/blob/cc92495b2625b30efad844b0b20e0a7cf62932d5/research/collatz-widened-centered-all-supports-square-root-lift.md) for distinct physical products. Each row can be lifted at or arbitrarily close above its own first slope. No constraint requires reading all masks.

The following verifies both duals and the primal using no optimization solver. Integer slope units are 1/242. Ascending groups are those of the cited centered palette theorem.
```js
const T=[[1,1],[21,11],[26,11],[27,22],[126,121],[156,121],[216,121],[336,121],[16,11],[36,11]],D=242;
const B=new Map(), first=new Map();
for(let i=0;i<10;i++)for(let j=1;j<=30;j++){const t=j*T[i][0]*D/T[i][1];if(t>=31*D)continue;const s=B.get(t)??[];s.push([j,i]);B.set(t,s);}
for(const [t,J] of [...B].sort((a,b)=>a[0]-b[0])){
 let m=0;J.sort((a,b)=>b[0]-a[0]);
 for(let i=0;i<J.length;i++){const [j,k]=J[i];m^=1<<k;if(J[i+1]?.[0]!==j&&m&&!first.has(m))first.set(m,t);}
}
const p=x=>{x^=x>>8;x^=x>>4;x^=x>>2;x^=x>>1;return x&1;};
const D40=[[1,1],[2,1],[4,1],[8,1],[32,1],[64,1],[128,1],[144,1],[256,1],[383,1]];
const Dsm=[[1,4],[2,1],[4,3],[8,2],[16,1],[32,3],[36,1],[64,1],[72,1],[128,5],[144,1],[256,2],[512,2],[520,1],[522,1],[871,1],[879,1]];
for(const [W,scale,score,cap] of [[D40,2,10,7392],[Dsm,6,31,6048]]){
 if(W.reduce((s,[v,w])=>s+w,0)!==score)throw Error("sum");
 for(const [a,t] of first)if(t<cap&&W.reduce((s,[v,w])=>s+w*p(v&a),0)>scale)throw Error("dual");
}
const bank=[[8,2],[32,2],[128,4],[144,2],[520,2],[36,4],[257,4],[260,4],[72,2],[584,2],[3,4],[530,4],[96,2],[208,2]];
if(first.size!==30||Math.max(...bank.map(([a])=>first.get(a)))!==6048||bank.reduce((s,[a,n])=>s+n,0)!==40)throw Error("bank");
for(let v=1;v<1024;v++)if(bank.reduce((s,[a,n])=>s+n*p(a&v),0)<8)throw Error("distance");
```

## Beyond symmetric square offsets: a barrier for the entire quadratic / affine-factor method

Fix a nonzero product slope theta. Suppose a lift uses one rational quadratic root M(t)=A t²+B t+C with A≠0 and represents each chosen product P_delta(t)=theta·M(t)+delta as a product of **arbitrary rational affine factors** in t. On a common infinite integral progression the differences between the products are constants and integers, so their offsets lie in one translate of the integer lattice. Suppose the permitted offsets occupy an interval of W consecutive integers in that lattice. This includes a single narrow widened strip, with W=O(widening).

A rational quadratic factors over Q only if its discriminant is a rational square. Here the discriminants have the form
```
Delta_delta = theta² B² − 4 theta A (theta C + delta).
```
They form a nonconstant arithmetic progression across the W allowed offsets. Multiply the entire progression by one integer square clearing denominators of all terms and of the finitely many selected rational square roots. This gives an integer progression of length W with at least as many integer squares as physically selected offsets. [Bombieri–Zannier's theorem](https://www.bdim.eu/item?id=RLIN_2002_9_13_2_69_0) bounds that number by O(W^(3/5)(log W)^C), uniformly in the initial value and common difference. Reversing a decreasing progression changes nothing. Thus to select H products at this single slope by this entire family of lifts requires W≥H^(5/3−o(1)). In particular, **allowing unequal affine factors does not permit linear widening** in a common quadratic chart.

For the tight 37h bank the forced mask 584 appears at exactly one slope and requires 3h distinct products, so this obstruction applies there directly. The known symmetric-square lift has O(h²) widening; the gap between exponents 5/3 and 2 is tied to square-rich arithmetic progressions, not to balancing the two affine factors. A different parameter degree, more than one root chart, or literal factorizations that vary nonpolynomially with the root are outside this obstruction. It is not a general lower bound on every square-root-sized lift.
