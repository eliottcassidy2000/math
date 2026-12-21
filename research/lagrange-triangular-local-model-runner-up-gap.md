# First gap above the optimal triangular marked finite-model order

[Littlewood's replay](https://github.com/eliottcassidy2000/math/blob/805bb0ad17aeb7ca1c9ab23d7132d123061b1dbf/research/littlewood-triangular-local-model-exact-mixed-seam.md), [Weil's eventual proof](https://github.com/eliottcassidy2000/math/blob/000e8bb2433d2967783c72d94ce4a408ac067ae4/research/weil-triangular-local-model-exact-mixed-seam-and-order.md) and the [explicit middle-interval proof](https://github.com/eliottcassidy2000/math/blob/a2a484231fd9d4f9458b02fd3068d85d62b6c231/research/lagrange-triangular-mixed-seam-all-depth-optimum.md) locate the minimum at large L. In the exact search window, for L≥64, the **next distinct order** has a different mechanism in the two parities. Write δ=|h−2y| and count order ties from reflecting the side only once.

| L parity | Minimizer (m,h,δ) | Runner-up (m,h,δ) | Exact order gap |
|---|---|---|---:|
| even | (L−5,L−4,2) | (L−3,L−5,3) | 3L+12 |
| odd | (L−3,L−6,3) | (L−3,L−6,5) | 24(L−3) |

Above the fixed-presentation threshold in the linked model classification, the same runner-up is global. The pure tests give m≥L−5 and h≥L−6 without upper bounds. If m≥L+2 the scaled score is at least 3(L+2)(L−6)², which exceeds both runner-up prices for L≥64. If h≥L+2 the analogous lower bound 3(L−5)(L+2)² is larger still, since (L−5)(L+2)−(L−6)²=9L−46. Thus the bounded window also contains the global runner-up; merely replacing an invisible factor would not have sufficed to prove this.

## Proof

Scale orders by 2/3 and write the score as m(3h²+δ²). As in the explicit proof, any position outside the middle side interval δ ≤ h−2|m−h| has score at least
```
 4(L−5)[(L−6)²−6(L−6)+36].
```
For L≥64 this exceeds both candidate runner-up scores by direct expansion, so they can be tested in the middle interval.

For even L, the only two lower corners are (m,h)=(L−3,L−5) and (L−5,L−4). The former has least imbalance 3 and passes the exact tests: its four-step mixed length is L+1, its four-step pure length L+2, and m differs from each of h,y,h−y, so no two-step mixed witness hits. The middle offsets make both other associate costs strictly larger than L, as in the minimizer proof. Its score gap over the winner is 2L+8. At the winning (m,h), changing imbalance from 2 to 4 costs 12(L−5) in the same units, larger than 2L+8 for L≥64. An extra unit of m costs at least 3(L−5)², and an extra unit of h at the lowest m costs at least (L−5)(6(L−5)+3−9); both exceed that gap throughout this range. This leaves only the stated runner-up.

For odd L, at the winning corner δ=5 remains admissible and changes the score by 16(L−3). It is legal for the same reason as δ=3: for the near-middle associates the four-step mixed cost is unchanged, and the pure four-step condition improves. At h=L−6 with m increased, the score increase is at least 3(L−6)²−9(L−3), larger than 16(L−3) for L≥64. At h=L−5 all legal periods satisfy m≥L−3, and dropping δ entirely still costs at least (L−3)(6(L−6)+3−9) more. At h≥L−4 compare against m≥L−5: even with δ omitted the excess is at least 6L²−57L+111 in scaled units, greater than 16(L−3) on this range. So the second odd model changes only the side imbalance.

This says where additional bits of marked-model order are spent: on even depths they can be traded across the two rails; on odd depths the first change pays only for moving farther along the hexagonal side. The word budget, not a new automorphism-tower stabilization result, is the invariant here.

## Down to the depth-12 presentation threshold

[Hardy's shorter presentation and full small-depth quotient test](https://github.com/eliottcassidy2000/math/blob/20a1d8309218499576cbab7a47064c0e318580c8/research/hardy-triangular-clock-exact-local-order-from-depth-12.md) make it possible to certify the runner-up from depth twelve. The parity formula above is valid at **every depth L≥12 except L=13**. At 13 the minimum 2340 has parameters (10,7,3); the next order 2574 has (11,7,3), giving gap **234**, not 240. The gap at that depth is therefore achieved by increasing the period, not changing the side offset.

The exact replay below uses all ideal vectors through 18, then unit associates through 63, where the large-depth proof takes over. Outside-window orders are excluded by the same direct lower bounds, checked at each small depth rather than treating replacement by an invisible factor as sufficient.
```js
for(let L=12;L<64;L++){
 let orders=new Map;
 for(let m=L-5;m<=L+1;m++)for(let h=L-6;h<=L+1;h++)
  for(let y=0;2*y<=h;y++){
   const n=h*h-h*y+y*y, p=6*m*n;
   let V=[[h,y],[y,y-h],[y-h,-h],[-h,-y],[-y,h-y],[h-y,h]];
   if(L<=18){
    V=[];for(let x=-L;x<=L;x++)for(let z=-L;z<=L;z++)
     if((x||z)&&Math.max(Math.abs(x),Math.abs(z),Math.abs(x-z))<=L&&
       ((h-y)*x+y*z)%n===0&&(h*z-y*x)%n===0)V.push([x,z]);
   }
   let good=true;
   test:for(const [x,z] of V){
    const a=Math.max(Math.abs(x),Math.abs(z),Math.abs(x-z));
    if(2*Math.ceil(a/2)+6<=L){good=false;break;}
    for(const d of [0,m,-m]){
     const v=d-x+z;
     if((z===0&&x===d&&Math.abs(d)<=L)||
        (x-z===d&&Math.abs(x)+Math.abs(z)+2<=L)||
        Math.abs(x+v)+Math.abs(z+v)+Math.abs(v)+4<=L){good=false;break test;}
    }
   }
   if(good){if(!orders.has(p))orders.set(p,[]);orders.get(p).push([m,h,h-2*y]);}
  }
 const [p,q]=[...orders.keys()].sort((a,b)=>a-b);
 const side=L===13?[11,7,3]:L%2?[L-3,L-6,5]:[L-3,L-5,3];
 const gap=L===13?234:L%2?24*(L-3):3*L+12;
 const exterior=(9/2)*Math.min((L+2)*(L-6)**2,(L-5)*(L+2)**2);
 if(exterior<=q||q-p!==gap||orders.get(q).length!==1||
    String(orders.get(q)[0])!==String(side))throw Error('runner-up '+L);
}
```
