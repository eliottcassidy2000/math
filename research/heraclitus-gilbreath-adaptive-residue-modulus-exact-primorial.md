# Exact cost of a record-chosen residue modulus at sharp four-gram width

A [fixed modulus can miss every gap](https://github.com/eliottcassidy2000/math/blob/1c425be9160bb3de224b1420fe1febba6b72d3cb/research/littlewood-gilbreath-sharp-fourgram-arbitrary-modulus-collision.md), whereas [one exact read of gap 9 determines first failure](https://github.com/eliottcassidy2000/math/blob/e6fa798d450d25f3fe0f0816e551c183e2e8936b/research/gilbreath-fourgram-gap-nine-and-arbitrary-modulus-blindness.md). The [fiber census](https://github.com/eliottcassidy2000/math/blob/a718387ce103ab3438f9fa99abaab6d003eb49ab/research/gilbreath-fourgram-one-record-chosen-comparison-and-fixed-three.md) shows an ambiguous pinned width-13 record has exactly two tapes before the wheel checks. Here the modulus may be chosen from that exact record, and the read is the residue of gap 9. The relevant cost is the modulus, not the cost of a separate record-chosen threshold query.

Let H bound all half-gap values. Let P(q) be the product of primes strictly less than q, and L(m)=lcm(1,...,m−1). Over all ambiguous records, the worst optimal **prime modulus** is exactly

    max { prime q : P(q) ≤ H−16 },        H ≥ 16 + 510510.

With arbitrary positive integer moduli the corresponding answer is

    max { m : L(m) ≤ H−16 },             H ≥ 16 + lcm(1,...,18).

The maximum in the second expression necessarily occurs at a prime power. For example at H=510526 the worst optimal prime modulus is 19. These exact formulas concern the wheel model, not prime realization.

## The marked gap-nine floor

The two possible values at gap 9 are distinct. Write their difference in magnitude as δ. If 17# divides δ, the smaller candidate is at least **16**. To verify the floor, take the 36 oriented literal-prefix patterns of the cited width-13 census. Mark one of the two gap-nine labels as the smaller one and try values 1 through 16, respecting all literal constraints and distinct classes. At each of 3,5,7,11,13,17 require the two gap-nine labels to have the same residue and the two tapes to pass their own prime wheels. These are only necessary tests, even allowing different starts. Every test with marked value below 16 fails; three patterns remain at 16. No parity assumption is needed for the rejection, so omitting the test at 2 is safe. The lower-bound examples use full 17# divisibility.

## Both bounds

For a two-word record, a gap-nine modulus works exactly when it does not divide δ. If the least workable prime is q≥19, all primes ≤17 divide δ, so δ≤H−16 and P(q) divides δ. The same argument for the least workable integer m≥19 gives L(m) | δ. A smaller workable modulus is already below the displayed extrema. For the reverse inequality use the two shifted loops in the cited fixed-modulus example, with the larger gap y=16+P(q) for the prime case or y=16+L(m) for the integer case. At the thresholds in the theorem both increments are multiples of 17#. The two words share an admissible start at every prime, and give different failure depths; their gap-nine difference is precisely the chosen increment. It is divisible by every smaller permitted modulus but not by the displayed one. At the extremal m in the integer case, L(m+1)>L(m), hence m must be a prime power and cannot divide L(m). This proves sharpness without an unbounded search over words.

## Exact replay of the floor

Use the JavaScript of the pinned [36-pattern census](https://github.com/eliottcassidy2000/math/blob/a718387ce103ab3438f9fa99abaab6d003eb49ab/research/gilbreath-fourgram-one-record-chosen-comparison-and-fixed-three.md) up to and including the assertion of 36 marked pairs. Replace the rest by the following check:

```js
function close(a,b,V,p,small,mark){
 const q=V.map(x=>x==null?-1:x%p), I=a[8],J=b[8],all=(1<<p)-1;
 if(q[mark]>=0&&q[mark]!==small%p)return false;q[mark]=small%p;
 if(q[I]>=0&&q[J]>=0&&q[I]!==q[J])return false;
 if(q[I]>=0)q[J]=q[I];else if(q[J]>=0)q[I]=q[J];
 function mask(w){let s=0,m=1;for(const t of w){s=(s+q[t])%p;m|=1<<s;}return m;}
 function go(i){if(i===q.length)return mask(a)!==all&&mask(b)!==all;if(q[i]>=0)return go(i+1);
 for(let x=0;x<p;x++){q[i]=x;const Jj=i===I?J:i===J?I:-1,old=Jj<0?-1:q[Jj];if(Jj>=0)q[Jj]=x;if(go(i+1))return true;if(Jj>=0)q[Jj]=old;}q[i]=-1;return false;}
 return go(0);
}
const out=[];
for(const [a,b,V] of keep.values())for(const mark of [a[8],b[8]])for(let s=1;s<=16;s++){
 const I=a[8],J=b[8];if(I===J)throw Error("slot nine");
 if(V[mark]!=null&&V[mark]!==s||V.some((x,i)=>i!==mark&&x===s))continue;
 const other=mark===I?J:I;if(V[other]!=null&&V[other]<=s)continue;
 if([2,3,5,7,11,13,17].slice(1).every(p=>close(a,b,V,p,s,mark)))out.push([s,a.join(""),b.join(""),V]);
}
if(out.length!==3||out.some(row=>row[0]!==16))throw Error(JSON.stringify(out));
console.log(out);
```
