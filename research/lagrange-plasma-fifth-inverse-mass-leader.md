# Plasma inverse mass: a fifth strict leader

With the [source's omission certificate](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/two_largest_classes.tex#L355-L430) and [Heraclitus's first four](https://github.com/eliottcassidy2000/each-problem/commit/938ee4f02415d2d8ad5c1d8638fcef34d237c3ae), for every n≥76 the strict top five normalized inverse-gap masses occur at

    −1, x_(n−3), x_(n−2), x_(n−4), x_(n−5),
    x_r = −1 + 3^r/2^(r+1) mod 3^n.

The fifth–sixth gap is >0.00020 in this normalization. This is not a positive-basin result.

## Keep the omitted weight outside the prefix multiplier

Use the same retained tree (E=34,K=64), mass W=1570026883/1073741824, and omission Δ<.000041. Source formulas give B(h,r)=3 C_h/4+R(h,r); write U=1.463 for the uniform mass bound. For h>12, apply the prefix estimate D_h(z)≤U D_12(z) only to the **retained** summands, and directly bound the omitted part at depth h by UΔ. In particular,

    B(h,r) ≤ (3/4)(W+Δ) + U (R_12,ret + W ε_12 + Δ).

There is no second U factor on omitted tree weight. The 12-column integer replay has R_12,ret < .000620. The rounding term W ε_12 is <.000001, so the right side is <1.097660. This holds uniformly in r because all retained summands are nonnegative. At h=5 and n≥76 every retained term is present; its lower bound is >1.097865. The finite other h in {1,6,…,12} have upper bounds <1.096857 (rounding and UΔ together <.000060). The earlier first-four ranking stands, and all nonfamily nonmode masses are <1.045858 by Heraclitus's bound. The resulting separation is >.000205 from the largest possible remainder; the statement uses the weaker >.00020.

## Exact replay of the additional comparisons

```js
console.log((function(){
const S=1n<<80n,E=34,K=64,L=12,scale=S*(1n<<34n),ds=[[S]];
for(let h=1;h<=L;h++){const m=3**h,prev=ds.at(-1),a=new Array(m).fill(0n);let x=1,p=0n;
 for(let i=0;i<82+h+2*3**(h-1);i++){p=p/2n+(x%3===1?prev[(x-1)/3]:0n);x=(x%2===0?x:x+m)/2;a[x]=p;} ds.push(a);}
let e=new Array(L+1).fill(0n),st=[[1,0,0]],W=0n,v=0;
while(st.length){const [y,k,a]=st.pop(),w=1n<<BigInt(E-a);v++; W+=w;
 if(y>3){const z=2**(a-1)-y;for(let h=1;h<=L;h++){const m=3**h;e[h]+=w*ds[h][((z%m)+m)%m]}}
 if(k<K&&y%3)for(let g=y===1?3:y%3;g<=E-a+1;g+=2)st.push([(2**g*y+1)/3,k+1,a+g-1]);}
const ok=(x)=>{if(!x)throw Error("certificate fails")};
ok(v===487438&&W===1570026883n*16n);
ok(e[12]*1000000n<620n*scale);
const B=h=>3n*ds[h].at(-1)*(1n<<34n)+4n*e[h]; // denominator 4*scale
ok(B(5)*1000000n>1097865n*4n*scale);
// Epsilon plus omitted remainder is less than .000060 at h≤12.
for(const h of [1,6,7,8,9,10,11,12])ok(B(h)*1000000n<1096797n*4n*scale);
ok(3n*1462243n*1000n+4n*1463n*662n<4n*1000n*1097660n);
return {v,R12Numer:e[12].toString(),denom:scale.toString(),B5Numer:B(5).toString()};
})());
```

## Splices

* [Ternary residue extinction and terminal phase folds](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adaptive-residue-cover-and-terminal-initialized-vector-phase-fold.md): a finite prefix can close an infinite tail if the terminal charge is attached on the correct side. Here omitted tree mass never visits the finite prefix table.
* [Balanced reveal residue occupancy](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-reveal-residue-occupancy-movement.md): a refinement preserves existing labels but changes the occupancy of individual children. The new columns refine the very same weighted source list, rather than resampling tree vertices.
* [Capped gap wheel and marked component](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/capped-gap-wheel-component-missing-residue.md): deleting candidates without preserving their component can obscure the surviving extremal class. The source's mode-family gate is what makes this small ranked comparison exhaustive.

The sixth-place candidate has small-h evidence but no separation from the full large-h remainder in this certificate.
