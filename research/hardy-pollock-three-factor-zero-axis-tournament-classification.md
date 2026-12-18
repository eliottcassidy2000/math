# Zero axes expose two genuinely cyclic three-factor Pollock half-banks

The [two-factor signed Ferrers theorem](https://github.com/eliottcassidy2000/math/blob/eb9695ce7a61099dfc1a9e7c055d1b3cf7d9d8af/research/pollock-zero-target-half-density-ferrers-crt-classification.md) classifies equality in the four-slot zero-target avoidance bound. Its three-factor sign *cube* only treats nonzero coordinates. Adding the axes instead gives a tournament classification and a sharp separation between length three and length four.

Choose one nonzero magnitude on each of three independent odd factors of characteristic greater than three. Restrict each coordinate to its signed magnitude and zero, identified with {−1,0,1}. Exclude the origin and keep half of the 26 other labels. Repeated residue labels are allowed as different physical indices in a periodic bank. Avoiding four indices whose index sum and cubic sum are both zero is equivalent on this restricted cube to avoiding four signed vectors with literal coordinate sum zero: the signed coordinate sums are in [−4,4], and the cubic coordinate is proportional to the signed coordinate.

**Classification:** there are **14** avoiding banks after orienting the three axes positively, hence **112** labeled banks before axis normalization. Of the 14, twelve are strict linear halfspaces; the two others encode the opposite directed 3-cycles. Each cyclic bank supports a three-index zero-index/zero-cube sum even though it prohibits every four-index one.

## Proof without a census

Every avoiding half-bank is an antipodal transversal, since a pair of opposites used twice already makes four. Flip coordinate signs so e₁,e₂,e₃ are in the bank. Restrict to any two-coordinate face including its axes. In that face the [signed Ferrers rule](https://github.com/eliottcassidy2000/math/blob/eb9695ce7a61099dfc1a9e7c055d1b3cf7d9d8af/research/pollock-zero-target-half-density-ferrers-crt-classification.md) forces e_i+e_j in the bank; directly, keeping −e_i−e_j forces one more cell in its sign row or sign column, and those two cells together with two copies of the positive owner's axis sum to zero. The two mixed-sign choices decide exactly one tournament arrow for each pair: i beats j when e_i−e_j is kept. The full positive corner is forced, since its negative sums to zero with the three positive axes.

There remain just three antipodal pairs: a_i=e_i−e_j−e_k versus −a_i, with {i,j,k} the three axes. Call a_i a dominant choice. Two dominant choices a_i,a_j cannot coexist, since they sum to −2e_k. If i loses to j, a_i plus two copies of e_j−e_i and the necessarily present −a_j sum to zero. Thus a dominant choice can occur only at a vertex beating both others.

If there is a dominant choice at a top vertex, choose positive real weights in the tournament order and give the top vertex greater weight than the sum of the other two. Exactly the specified vectors have positive dot product, so no positive number of them sums to zero. There are six such banks. If there is no dominant choice, every kept vector other than a mixed-sign difference has strictly positive coordinate sum. A zero-sum four-multiset would have to consist of four directed differences. Its edges would give a balanced directed multigraph on the three axes. An oriented triangle has no directed cycles except the possible single 3-cycle, so no length-four circulation exists. This gives eight banks, one per tournament. Six transitive ones are strict halfspaces (choose nearly equal positive weights in the specified order), and the two cyclic ones cannot be: their three differences already sum to zero. The classification follows.

## Lifting the cyclic exception

The same obstruction survives in larger full residue products, even with several magnitudes per coordinate. For every local factor regard each nonzero magnitude as a separate signed coordinate. For four terms, zero index and cube sums force an opposite pairing in each local factor (the exact four-term factorization in the Ferrers theorem), so the lifted vector sum is literally zero in each magnitude coordinate. Fix three magnitudes in three distinct factors and put the cyclic bank on their ternary cube. Order all other magnitude coordinates in any priority list. If a label uses any such priority coordinate, take it iff its *highest* used coordinate is positive; otherwise use the cyclic bank. This is an antipodal transversal on all nonzero labels. In a hypothetical forbidden four-sum, the highest priority coordinate used by any of its vectors could only appear positively and cannot balance. Thus any four-sum would lie in the small cube, where it is ruled out. The cyclic three-sum is still present. The same construction works for the relevant unit-pulled-back prime powers by the literal opposite-pair lift. It shows why a global linear separation argument cannot classify all four-slot extremizers once a third factor is available.

## Replay

```js
const A=[];for(let x=-1;x<=1;x++)for(let y=-1;y<=1;y++)for(let z=-1;z<=1;z++)if(x||y||z)A.push([x,y,z]);
const key=a=>a.join(","), I=new Map(A.map((a,i)=>[key(a),i]));
const neg=i=>I.get(key(A[i].map(x=>-x)));
const reps=A.map((_,i)=>i).filter(i=>i<neg(i));
const forbid=new Set;
for(let a=0;a<A.length;a++)for(let b=a;b<A.length;b++)for(let c=b;c<A.length;c++){
 const d=I.get(key(A[a].map((x,j)=>-x-A[b][j]-A[c][j])));if(d==null||d<c)continue;
 const Q=[a,b,c,d];if(Q.some(z=>Q.includes(neg(z))))continue;
 forbid.add(Q.reduce((m,i)=>m|1<<i,0));
}
const banks=[];
for(let j=0;j<(1<<reps.length);j++){
 const ids=reps.map((i,k)=>(j>>k&1)?i:neg(i)),mask=ids.reduce((m,i)=>m|1<<i,0);
 if([...forbid].some(f=>(f&mask)===f))continue;
 const axes=[I.get("1,0,0"),I.get("0,1,0"),I.get("0,0,1")];if(axes.every(i=>mask>>i&1))banks.push({mask,ids});
}
const linear=new Set;for(let x=1;x<=12;x++)for(let y=1;y<=12;y++)for(let z=1;z<=12;z++){
 const D=A.map(a=>a[0]*x+a[1]*y+a[2]*z);if(D.includes(0))continue;
 linear.add(D.reduce((m,x,i)=>x>0?m|1<<i:m,0));
}
const exceptional=banks.filter(b=>!linear.has(b.mask));
if(forbid.size!==172||banks.length!==14||linear.size!==12||exceptional.length!==2)throw Error("classification");
const w=I.get("1,-1,0"),v=I.get("0,1,-1"),u=I.get("-1,0,1");
if(!exceptional.every(b=>[w,v,u].every(i=>b.mask>>i&1)||[w,v,u].every(i=>b.mask>>neg(i)&1)))throw Error("the two cycles");
console.log({forbid:forbid.size,normalizedBanks:banks.length,strictHalfspaces:linear.size});
```
