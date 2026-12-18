# One-cut primitive image widths meet first-exit packets

On [Banthia's stated inputs](https://github.com/anotb/collatz-density/blob/main/cycles/README.md), any nontrivial positive cycle has at least **122,204,608,795,386 odd sites at or above twice its minimum**, with no period ceiling. The theorem restricts cycle shape and does not discard any candidate solely on its length.

Combine [Hardy's primitive terminal-image bound](https://github.com/eliottcassidy2000/math/blob/3759a0b75c37a540c56bd7988eb7120ce82ebb60/research/hardy-collatz-reverse-itinerary-primitive-mod-three-budget.md) and the [low-run slack debit](https://github.com/eliottcassidy2000/abstract-structures/blob/be2b610c9598efaa5248a5801c997030f5e7f3f6/concepts/shared-height/collatz-return-run-slack-per-low-pair.md), but count overlapping high-source and high-image marks just once.

Let k,h be the odd-site and halving counts, m the minimum, s the number of sites at least 2m. A low site x satisfies 3x+1<4m. There are at least 2k−h one-halving sources. **Every non-low one-halving source has a high image**, whether or not the source is already high. Since the cycle map is injective, at most s such sources exist. Thus the number of low pairs is at least B=max(0,2k−h−s); there is no separate debit for high sources. This is a terminal matching, not an independence assumption.

Use the same disjoint low-pair packets and their terminal buffer as the low-run paper, but charge 61/450 for a high site and demand slack 1/300 per low pair. If the buffer is high, it is ≥9m/4, so its reciprocal plus surcharge is ≤4/9+61/450=7/12−1/300. This gives the first pair its slack within the 3/4-per-site budget. Each further pair costs ≤40/27<3/2−1/300. If the buffer is not high, the rational margins in the original low-run slack paper are unchanged, since no site in the packet is high. High leftover sites respect the new surcharge, and there is at most one threshold leftover with excess <1/1000. We obtain the common reciprocal budget
```
W(s)=3k/4−(61/450)s+1/1000−max(0,2k−h−s)/300
m < W(s)/(3Λ),      Λ=h log 2−k log 3.
```
The primitive terminal estimate gives k−s < sr+4(r+1)/3+m/3^(r+1), for each r≥0. That uses named terminal progressions to pay for the residue deletion, without double-charging the height register. Its proof also works at real endpoints with the one-cut partition in the cited note. Since W decreases, freeze any valid lower quota S₀ and sweep depths to get a new valid quota by integer division.

Beyond the 447 listed lengths, k>7.6·10^16. For k≤10^19 use the [second rational window](https://github.com/eliottcassidy2000/math/blob/25dc6fafd9526f11650b90b2b114f31c644c6328/research/collatz-all-period-packed-log-gap-band-bound.md), giving Λ>.49/22803850947114245497. Take r=43; even with m<k/(3Λ), the width term m/3^(r+1) is below k/10. This gives (s+4/3)(r+1)>.9k. For k>10^19 take r=ceil(20(log(3k)+1)^2)+2 and use the Laurent bound in that same note. Then m/3^(r+1)<k/20. Since [20(log(3k)+1)^2+4]/k decreases and its numerator is <42324 at 10^19, we get s+4/3>.95·10^19/42324. Both tail bounds exceed the finite minimum, so the claim uses no upper period horizon.

Cross-read: the [square-sum port transform](selberg-square-sum-25-reflection-integral-edge-transform.md) keeps the named endpoint, the [old 110 comparison](https://github.com/eliottcassidy2000/math/blob/8305e60930952c16566f75d26e8a62befbd40de4/research/collatz-fermat-factor-641-receipt-clock-and-prime-run-obstruction.md) gives the disjoint first-exit packet, and the odd-square [height/shape distinction](../05-knowledge/results/odd_square_20260921_triangles.md) keeps the reciprocal normalization separate from integer parity and ternary residue marks.

Exact replay:
```javascript
const S=10n**65n;
function logI(d){
 let x=0n;for(let j=0n;j<70n;j++) x+=2n*S/((2n*j+1n)*d**(2n*j+1n));
 const b=141n*d**139n*(d*d-1n);return [x,x+70n+(2n*S+b-1n)/b];
}
const [lo2,hi2]=logI(3n),[lo3,hi3]=logI(2n);
const p=766512153894657n,q=483615324366283n,P=6815479227973696n,Q=4300088629776831n;
const N=P+Q,M=p+q,cap=200000000000000000n;
let rows=0,best=null;
for(let u=1n;N*u<=cap;u++) for(let v=0n;N*u+M*v<=cap;v++){
 const k=Q*u+q*v,h=P*u+p*v,D=h*lo2-k*hi3;
 if(D<=0n){if(h*hi2-k*lo3>=0n)throw Error('log sign');continue;}
 const E=Array.from({length:101},(_,r)=>3n**BigInt(r+2)*D);
 const quota=s=>{
  let f=0n;
  const B=2n*k-h-s,W=6750n*k-1220n*s+9n-30n*(B>0n?B:0n);
  for(let r=0n;r<=100n;r++){
   const a=(9000n*k-12000n*(r+1n))*E[Number(r)]-W*S;
   const b=9000n*(r+1n)*E[Number(r)];
   if(a>=0n && a/b+1n>f)f=a/b+1n;
  }
  return f;
 };
 let s=0n;
 for(let i=0;i<40;i++){const t=quota(s);if(t===s)break;
  if(t<s||i===39)throw Error('iteration');s=t;
 }
 if(best===null||s<best)best=s;
 rows++;
}
if(rows!==447||best!==122204608795386n)throw Error('replay mismatch');
```
