# Two new center palettes and an exact dyadic capacity

For odd C≡7 mod 8, the exact certified palette density **over all powers of two** is 5/8. With the ternary chart one obtains density **13/18 for C≡2 mod 3**. The 13/18 is a lower bound on all-moduli palette density, not an optimality claim there. It gives induced-star height coefficient at most 324/169, with the [stretched-exponential relative error from private leaf transfer](https://github.com/eliottcassidy2000/math/blob/5884ecc31d170227e4c6c282c266d3cda559ac31/research/square_sum_fixed_centers_parity_switch_and_port_reduction_20261214.md). The first example is C=23. All odd centers have nonsquare 2C. The [previous combined classification](https://github.com/eliottcassidy2000/math/blob/c6380d5442e2d029771a48f12ef1dbaf27a3c85f/research/square_sum_odd_center_all_moduli_palettes_and_ternary_coupling_20261214.md) handled the attainment of its corresponding upper envelopes for C≡3,5 mod 8.

Keep every even root. An even–odd port sum is 3 modulo 4, and an even–even sum is 2 modulo 4, so only odd–odd comparisons matter. For odd roots write a²=1+8x and b²=1+8y. Then
$$a^2+b^2-2C=4\left(2x+2y-(C-1)/2\right).$$
For precision at least 32 this is a square residue exactly when
$$x+y\equiv (C+1)/4\pmod 4,$$
since the parenthesis is odd and is a square exactly when it is 1 mod 8. The four x-classes are equally frequent. The right side is even, so the dyadic conflict relation couples two classes to themselves, and exchanges the remaining two. In a palette certified modulo a power of two, self-coupled classes are barred and the exchanged classes cannot both be used. Exactly one quarter of odd roots can be kept (one exchanged class), proving total density 5/8. Call it R.

For C≡2 mod 3, include in the odd chart all A={t:3|t}, and also the roots in R that are units modulo 3 and not in B={t:t²≡2C mod 9}. Within A the sum is a nonsquare modulo 3. Across A and the added roots the difference b²−2C is a nonzero multiple of 3 modulo 9, so it is not a square modulo 9. Inside the added set, R already certifies every pair modulo 32. As B represents 2/9 of all ternary roots, the odd-chart density is 1/3+(4/9)/4=4/9, giving total 13/18.


## A weighted finite check

The following test verifies the lower palette at all center residue classes relevant modulo 288. It checks pairs of residue classes, including equal residues.

```js
const M=288,SQ=new Set(Array.from({length:M},(_,t)=>t*t%M));
for(let C=23;C<M;C+=24){
 const h=((C+1)/4)%4, r=Array.from({length:4},(_,x)=>x).find(x=>(2*x-h+4)%4!==0);
 const K=Array.from({length:M},(_,t)=>t).filter(t=>t%2===0||t%3===0||
  ((t*t-2*C)%9!==0&&((t*t-1)/8-r)%4===0));
 if(K.length!==208||K.some(a=>K.some(b=>SQ.has((a*a+b*b-2*C+2*M)%M))))throw Error(C);
}
```
