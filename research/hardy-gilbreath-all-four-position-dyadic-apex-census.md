# All four-position moment supports at dyadic widths

The [equal-pair-sum census](https://github.com/eliottcassidy2000/math/blob/97610ff56963d1d4085447736bd26afdb3621d3f/research/gilbreath-equal-pair-sum-support-dyadic-census.md) finds 5 symmetric supports at width 10. Here is the full bank, without the symmetry restriction. For width Q+2 with Q a power of two at least 4, pin top positions 0, 1 and Q+1. The number of four-position primitive even moment perturbations visible to the apex mod 4 on a shared sign sheet, counted by support, is

    2Q³/21 − 3Q²/4 + 11Q/6 − 10/7.

The counts for Q=4,8,16,32,64,128 are 0, 14, 226, 2410, 22010, 187674. Equal-pair-sum supports have only quadratic growth, so their fraction of the whole bank is asymptotic to 35/(16Q). This does not forecast the fraction of actual prime aliases.

## Proof

For four distinct positions x_i, the unique rational annihilator of moments 0,1,2 is proportional to the vector with entries 1/product_{j≠i}(x_i−x_j), by interpolation. After clearing denominators and dividing the gcd, coordinate i is odd exactly when S_i=sum_{j≠i}v_2(x_i−x_j) attains the largest of the four scores. The only movable odd binomial slot in row Q+1 is Q, so it must belong to the support and attain that maximum. (A common mod-four sign sheet does not change this parity coefficient.) This is a test for visibility, not an assertion of a literal apex pair (1,3).

Identify Q with zero in the Q binary residues; the three other slots are freely chosen distinct residues except 0 and 1. First allow 1 too, and write T(Q) for that larger count. Divide by the lowest binary bit and put m=Q/2.

- If all four words are even, strip the bit: this contributes T(m).
- If three are even, including the hub zero, the maximum is in their triple. Within any triple exactly two tie for maximum (the closest 2-adic pair); translation symmetry makes the hub one of those two for 2/3 of the triples containing it. The contribution is m(m−1)(m−2)/3.
- In a two-versus-two split the hub's pair must be at least as close as the odd pair. After dropping the low bit, the number of even partners of valuation h is m/2^(h+1). The number of unordered odd pairs with valuation at most h is (m/2)(m−m/2^(h+1)). Summing over h yields m(m−1)(2m−1)/6.
- With a lone even word the hub loses to the odd triple.

Thus T(Q)−T(m)=m(m−1)(4m−5)/6. Summing powers of two, T(Q)=2Q³/21−Q²/2+5Q/6−3/7. Now remove the supports containing the forbidden odd residue 1. In the 3-versus-1 split replace the m choices of the odd singleton by one when counting the removal. In the 2-versus-2 split, the removed odd pairs have 2/m of the total by translation symmetry within the odd block. The combined removal is (m−1)^2, giving the displayed expression.

## Replay

All 367,764 triples of movable positions through Q=128 were checked by direct valuation scores against the formula.

```js
let checks=0;
for(let Q=4;Q<=128;Q*=2){
 const val=x=>31-Math.clz32(x&-x);
 let count=0;
 for(let a=2;a<Q;a++)for(let b=a+1;b<Q;b++)for(let c=b+1;c<Q;c++){
  const L=[a,b,c,Q], S=L.map((x,i)=>L.reduce((z,y,j)=>z+(i===j?0:val(x-y)),0));
  count+= +(S[3]===Math.max(...S)); checks++;
 }
 if(84*count!==8*Q**3-63*Q**2+154*Q-120)throw Error(String(Q));
 console.log(Q,count);
}
console.log({checks});
```

The pinned width-ten census remains the actual-prime comparison; this result says nothing about actual-prime realization at larger widths or consecutive primes.
