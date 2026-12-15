# The pooled five-band guard has exact adaptive cost floor(5e/2)+2+s

This proves the [observed all-budget pattern](https://github.com/eliottcassidy2000/math/blob/481abec4ff747e1c51746e642ee3c03def462110/research/gilbreath_288_mod192_five_band_all_fault_budgets.md) for the mod-192 guard when a report may XOR two normalized threshold labels and repeats are allowed. Against e wrong **reports** and s recognized report erasures, exact adaptive cost is **floor(5e/2)+2+s**. Against the same faults, locating the band costs 3e+3+s even with arbitrary pooled binary questions ([separate localization lower bound](https://github.com/eliottcassidy2000/math/blob/6443e96a16ffdd3569fcffb37f0aa1338ef878d1/research/gilbreath_288_mod192_all_faults_three_capacity_potential_20261215.md)).

## The right reduction is a circle, then a square

Modulo complementing the reply, an XOR of two cuts reads membership in a circular interval of the ordered bands. Single cuts are allowed (use a constant exterior label). The three passing and two failing bands alternate along the line. The first and last passing bands are adjacent on the circle: merge them, restricting ourselves to circular intervals that do not separate them. This leaves four alternating bands; *every* circular interval of those four lifts to a permitted question of the original five. Conversely restrict to one representative of the merged pair for a lower bound; every original question restricts to a circular interval of the resulting four. Thus deciding the five-band guard is exactly the alternating-square game.

## Every weighted square state has a closed value

For each surviving candidate retain its residual lie budget. Negative means eliminated. If one verdict is absent, stop. With at most three survivors a circular interval reads the verdict directly; the cost is the sum of the largest remaining budget in each color plus one. This is also a lower bound from that opposite pair.

With four surviving vertices, use the square symmetries to write the cyclic order as (a,b,c,d), with a and c of one color, b and d of the other, a≥c, b≥d, a≥b. Then the exact value is
```
P + delta, where
P = a+b+1,
delta = max(0, min(d+1, floor((c+d−b+2)/2))).
```
For checking the comparisons, equivalently this is the maximum of P and the smaller of a+b+d+2 and a+floor((b+c+d)/2)+2. A reply decrements the budgets on its opposite side.

**Upper bound.** Ask the adjacent-pair question partitioning (a,d) and (b,c). Consider its two replies.

- Decrement (b,c). If b>d then P drops by one and c+d−b stays unchanged. If c just disappears, the old delta was zero since c=0 and b>d. If b=d, its other representative becomes the largest, P stays, and the inner expression c+d−b drops by two while the cap d+1 drops by one. The old delta was positive, so the value drops by one; if a label disappears, the old delta was just one.
- Decrement (a,d). If a>c and a>b, P decreases by one and neither term contributing to delta increases. If a=c, the other same-color label keeps the largest value, so P stays while both c and d decrease; the old delta was positive since c≥b. If a=b>c, swap the two color names after decrementing: P decreases by one, the inner expression c+d−b is unchanged, and the new cap can be ignored because the unchanged floor is at most the old cap (c≤b). At the disappearance boundary the same estimates reduce to the opposite-pair value.

**Lower bound.** For the chosen partition, the reply decrementing (b,c) decreases the value *exactly* one by the cases above. For the other balanced partition (a,b)|(c,d), decrement the two smaller budgets c,d. Then P stays, and delta decreases by at most one, including if a label disappears (when the old delta is at most one). For a singleton partition choose the reply that decrements just that singleton. The value is one-Lipschitz in each coordinate: on each ordering chamber this follows from the displayed maximum/minimum formula. At a tie a=b, its capped term is inactive because a+floor((b+c+d)/2)+2 is at most both possible caps; hence either color ordering gives the same value. Ties inside a color only exchange equal entries, so likewise introduce no jump. When c or d crosses from 0 to −1 the lost delta is at most one. These are all circular-interval partitions of a square. Therefore every permitted query has a reply decreasing the value by at most one. Induction proves the formula for every state, without bounding the lie count.

Initially a=b=c=d=e, giving 2e+1+floor((e+2)/2)=floor(5e/2)+2. Recognized erasures add s exactly: re-ask when erased, and for the lower bound front-load s erasures. This does not identify a pooled report with a physically fresh pair of raw labels, and it does not protect against a persistent fault shared across multiple report inputs.

## A finite check of the formula

```js
function value(v){
 let [a,c]=[v[0],v[2]].sort((x,y)=>y-x),[b,d]=[v[1],v[3]].sort((x,y)=>y-x);
 if(a<b)[a,b,c,d]=[b,a,d,c];
 if(a<0||b<0)return 0;
 const P=a+b+1;
 return c<0||d<0?P:Math.max(P,Math.min(a+b+d+2,a+Math.floor((b+c+d)/2)+2));
}
for(let a=0;a<=12;a++)for(let b=0;b<=a;b++)for(let c=0;c<=a;c++)for(let d=0;d<=b;d++){
 const v=[a,b,c,d], dec=(q,s)=>v.map((x,i)=>x-(Number(Boolean(q>>i&1))===s?1:0));
 const q=[1,2,4,8,3,9], hits=q.map(m=>1+Math.max(value(dec(m,0)),value(dec(m,1))));
 if(Math.min(...hits)!==value(v)||hits[5]!==value(v))throw Error(JSON.stringify(v));
}
```
