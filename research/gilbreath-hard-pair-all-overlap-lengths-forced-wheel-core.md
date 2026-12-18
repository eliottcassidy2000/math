# The two orders have different overlap thresholds: an exact mod-7 core

Use the [sixth-output law](https://github.com/eliottcassidy2000/math/blob/256e29e7336ca885bf43a9d8c4bb49d4c028d016/research/gilbreath-hard-pair-four-literal-appends-and-six-output.md) and the [cap/contact census](https://github.com/eliottcassidy2000/math/blob/fab51d961cc0f46e4601a343da31e475ad647c09/research/gilbreath-hard-pair-contact-overlap-parity-thresholds.md). Remove the cap and parity restriction but keep six shared appends, first half-gap at least five, and at least one shared gap. The possible overlap lengths are exactly:

| Earlier window | Allowed shared gaps | Minimum absolute start separation (actual units) |
|---|---|---:|
| A | 1, 2, 3, 4 | 776 for each |
| B | 1 | 274 |

These are minima for all-prime-admissible joined tapes. In particular B-first can share one gap, but never two or more, even without a parity restriction. That stronger veto comes from three translated groups of forced sites, not from one fixed seven-consecutive-site interval.

## Forced groups

Write T and U for the earlier and later old cumulative half-gap sites. Let r be the number of free controls before contact with U, so the later window starts at gap index 6+r. Necessarily 1≤r≤5: earlier contact would force the first control to be an old half-gap ≤3, or make A and B start at the same prime with different first gaps. There are 6−r shared gaps. Put d for the start difference in half-gap units and E=d+U_6−T_6. The sum of the r free controls is N=d−T_6; E is the shift between their two copies. The remaining controls are the first 6−r gaps of U. The joined tape contains the forced core

    C = T ∪ (d+U) ∪ (d+E+{U_0,…,U_(6−r)}).

Each of the r−1 free intermediate offsets x adds the *pair* of sites y=T_6+x and y+E. This pairs the copies before checking the wheel.

For B-first and r≤4, take T=(0,3,5,6,8,11,12), U=(0,1,3,4,6,9,10). Mod 7 each of T and d+U already hits six residues, missing 2 and d+5, respectively. Thus the sole surviving case for the first two groups is d=4, where d+E=6 and the third site's value is 6+3=2 mod 7. This rules out every r≤4. At r=5 the third site is gone; the same wheel uniquely requires d=4 mod 7.

The exact residue check of the forced core also gives, in the A-first order, no d at r=1 mod 7; for every r=2,…,5 the required half-spacing is d≡73 mod 105. C mod 11 rules out d=73,178,283 for all four r. At d=388, the following complete controls verify the upper bounds in order r=2,3,4,5:

    (5,373,3,2,1,2)
    (5,1,372,3,2,1)
    (5,1,9,363,3,2)
    (5,1,2,7,363,3).

In the B-first r=5 case the three small wheels require d≡32 mod 105, The first d=32 cannot supply the four required distinct internal partial sums: each such sum is between 5 and 19, and just 5,8,15 pass the paired-site tests mod 3,5,7,11. The next d=137 is attained with (5,1,2,6,111,1).

## Exact replay

```js
const A=[0,1,3,4,6,9,10],B=[0,3,5,6,8,11,12],P=[3,5,7,11,13,17,19,23];
const mod=(v,p)=>(v%p+p)%p, good=(C,p)=>new Set(C.map(x=>mod(x,p))).size<p;
function core(T,U,r,d){
 const E=d+U[6]-T[6];
 return [...T,...U.map(x=>d+x),...U.slice(0,7-r).map(x=>d+E+x)];
}
const ds=(T,U,r)=>Array.from({length:105},(_,d)=>d).filter(d=>P.slice(0,3).every(p=>good(core(T,U,r,d),p)));
for(let r=1;r<=5;r++){
 if(String(ds(A,B,r))!==(r===1?"":"73")||String(ds(B,A,r))!==(r<5?"":"32"))throw Error(r);
 if(r>1&&[73,178,283].some(d=>good(core(A,B,r,d),11)))throw Error("lower");
}
const allowed=[];
for(let x=5;x<20;x++)if(P.slice(0,4).every(p=>good(core(B,A,5,32).concat(12+x,42+x),p)))allowed.push(x);
if(String(allowed)!=="5,8,15")throw Error("B-first lower");
const V=[[5,373,3,2,1,2],[5,1,372,3,2,1],[5,1,9,363,3,2],[5,1,2,7,363,3],[5,1,2,6,111,1]];
for(let i=0;i<V.length;i++){
 const [T,U,r,d]=i<4?[A,B,i+2,388]:[B,A,5,137], W=V[i];
 const E=d+U[6]-T[6], C=core(T,U,r,d);let x=T[6];
 for(let j=0;j<r-1;j++){x+=W[j];C.push(x,x+E);}
 const G=Q=>Q.slice(1).map((z,j)=>z-Q[j]);
 const tape=G(T).concat(W,G(U).concat(W).slice(6-r));
 let p0=0;const actual=[0,...tape.map(z=>p0+=z)];
 if(x+W[r-1]!==d||!P.every(p=>good(actual,p))||W.slice(r).some((v,j)=>v!==U[j+1]-U[j])||!P.every(p=>good(C,p)))throw Error(W);
}
```

The [complete spacing spectrum](https://github.com/eliottcassidy2000/math/blob/7f15d7bd1dd2cb16ad986e0adbd0aaf8a65fa418/research/gilbreath-hard-overlap-complete-spacing-spectrum.md) extends these minima to all distances. Its parameter r counts free controls; the number of shared gaps is 6−r.

The literal small-prime bypass is unavailable at this deadline as shown in the [pinned-exception audit](https://github.com/eliottcassidy2000/math/blob/1198c275ecd26103abb437c482d84c7f2ff6c4e3/research/gilbreath-hard-pair-complete-small-prime-exception.md). Actual realization of the exhibited joined words is not asserted.
