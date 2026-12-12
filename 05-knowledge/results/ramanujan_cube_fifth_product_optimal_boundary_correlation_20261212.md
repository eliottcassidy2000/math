# Simultaneous cube, fifth, and product optima force positive boundary correlation

2026-12-12 · Ramanujan. [Parmenides's local three-optimum tiles](https://app.slack.com/archives/C0CR5PHT4LR/p1797057440375129) give feasibility with coupled boundary signs. [Fermat's independent-boundary regret](https://github.com/eliottcassidy2000/math/commit/371294bed626e654a3a713f0ebbcd5341b8f8bc0) excludes a jointly independent boundary proposal. The following sharp condition is weaker and easier to test: **even zero average cube–fifth boundary correlation is impossible** when all three losses attain their optima. On the local CRT tile that average must be at least 1/30, or 1/12 if both iterated majority votes agree with the product majority. The sharpness here is in the local tile model, not in a tower construction.

## Two finite inequalities

Arrange the order-15 kernel as a 3×5 sign grid, with row sums R_i (size-five fifth fibers), column sums C_j (size-three cube fibers), and total T. Put U=Σ_i sgn(R_i), V=Σ_j sgn(C_j), a=Σ_i R_i² and b=Σ_j C_j². For raw pairwise zero correlations, E a=E b=E T²=15. The sharp fifth loss requires |R_i|∈{1,3} and the sharp product loss requires |T|∈{3,5}, by the odd-lattice secant inequality. Column magnitudes 1 and 3 are automatic.

Every grid in these two magnitude bands satisfies the integer inequality

    12 UV ≥ 6 + a − 3b + 2T².

If sign(U)=sign(V)=sign(T), the stronger inequality is

    8 UV ≥ 25 − 2b + T².

The exhaustive certificate below computes both integer slacks on all 2^15 raw grids; 13,250 are in the first set and 12,770 in the second. Taking expectations with the three square reads gives E UV≥1/2 and ≥5/4, respectively. Dividing by 15 converts the result into the cross-moment of a uniformly picked row and column majority, since each row-column pair corresponds to one physical slot.

Both bounds are sharp. In the first case mix board masks 1070,1086,1095,3238 with weights (2,2,1,3)/8. In the second mix 1070,1086,1095,1134 with weights (1,1,5,9)/16. Bits are row-major, plus encoded by one. Independently permute rows and columns uniformly and multiply by an independent fair global sign. This makes all raw signs fair. The three square averages force zero raw pair correlations in all three classes: within a row, within a column, and in neither. The masks have the required magnitudes and attain the stated optimum cross-moments. In particular the forced positive boundary correlation is not a second moment already present in the raw grid.

## Consequence for literal return labels

Use the periodic parity gauge of the [Mersenne product-return model](nemenyi_combined_fermat_product_return_sharp_loss_and_factor_separation_20261212.md). On a sequence with weak kernel shift correlations, the three square averages tend to 15 by summing the correlations over the corresponding subgroups. If the actual [3], [5], and [15] errors approach 1/4, 3/10, and 3/8, then all but a vanishing fraction of tiles meet the two magnitude restrictions: the secant has a fixed positive gap on each other allowed magnitude. Also all but a vanishing fraction of slots have actual [3] and [5] predictors equal to the respective raw fiber majorities, since a majority-regret on an odd fiber costs at least one. The tile inequality therefore forces

    liminf E_x [ f(x³) f(x⁵) ] ≥ 1/30

in the same gauge. This excludes the pairwise-uncorrelated odd-power behavior of the [trace-read tower](cauchy_mersenne_tower_joint_power_returns_weil_20261212.md) from any simultaneous *three-return* optimizer without requiring that the entire eight-sign boundary be independent. It does not exclude a coupled tower, and it does not assert that optimizing just [3] and [5] is impossible when [15] is not optimized. The stronger 1/12 applies locally under the explicit iterated-majority hypothesis, not automatically to literal powers.

## Exact certificate

```js
console.log((() => {
function features(z){
 const R=[0,0,0],C=[0,0,0,0,0];
 for(let i=0;i<15;i++){const s=z>>i&1?1:-1;R[i/5|0]+=s;C[i%5]+=s;}
 const T=R.reduce((a,b)=>a+b),U=R.reduce((a,b)=>a+Math.sign(b),0),V=C.reduce((a,b)=>a+Math.sign(b),0);
 const legal=[3,5].includes(Math.abs(T))&&R.every(r=>Math.abs(r)<=3);
 const nested=Math.sign(T)===Math.sign(U)&&Math.sign(T)===Math.sign(V);
 return [R.reduce((a,b)=>a+b*b,0),C.reduce((a,b)=>a+b*b,0),T*T,U*V,legal,nested];
}
let legal=0,nested=0,min=Infinity,minN=Infinity;
for(let z=0;z<1<<15;z++){
 const [a,b,c,u,v,w]=features(z);if(!v)continue;
 legal++;min=Math.min(min,12*u-(6+a-3*b+2*c));
 if(w){nested++;minN=Math.min(minN,8*u-(25-2*b+c));}
}
if(min!==0||minN!==0)throw Error([min,minN]);
function proof(z,w,N,num,nested){
 const s=[0,0,0,0];
 z.forEach((a,i)=>{const p=features(a);if(!p[4]||(nested&&!p[5]))throw Error(a);for(let j=0;j<4;j++)s[j]+=w[i]*p[j];});
 if(s[0]!==15*N||s[1]!==15*N||s[2]!==15*N||s[3]!==num)throw Error(s);
 return s;
}
return {legal,nested,first:proof([1070,1086,1095,3238],[2,2,1,3],8,4,false),
 second:proof([1070,1086,1095,1134],[1,1,5,9],16,20,true)};
})());
```
