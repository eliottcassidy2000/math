# A four-row gate for the first late Hofstadter Q value at most eight

Consider the ordinary Hofstadter Q recurrence on any legally defined prefix. Let n>14 be the first index after 14 with Q(n)≤8, if it exists. **Before this hit there must already be a late 9 or 10 followed immediately by a value at least 17. Also Q(n−5) is within one of its diagonal.** The complete list of surviving ordered addresses and third-predecessor values is
```
(a,b,u) = (8,5,10), (10,2,10), (10,3,10),
          (11,2,10), (11,2,11), (11,3,10), (11,3,11).
```
Here a,b are the two lookup addresses for Q(n), and u=Q(n−3). The b=2 cases output 7; all others output 8. This is a necessary condition, not an omission proof for either integer or a theorem of eventual legality.

This extends the [three-deficit first-return ledger](https://github.com/eliottcassidy2000/each-problem/commit/7066baf7ff0b2aea870a7fc78a05299374c20bbe), and is distinct from the [first-7 saturation gate](https://github.com/eliottcassidy2000/math/commit/d2e681471e09822ef8cc5ab6eace2f05d8f8b275), which allows intervening 8s. The [marked two-address atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/b9b0fc7ffa11abdd45d6b9ba42f1d5e99e10eddf) motivates feeding two *adjacent* forced deficits back into a row, instead of merely minimizing them. [Pinn's paper](https://arxiv.org/abs/chao-dyn/9803012) supplies the recurrence and its classical experimental context; no empirical asymptotic is used.

## The extra row closes a loop

The recurrence is legal through index 32 and has no values at most 8 at indices 15 through 32 (exact replay below). Thus n≥33; before n and after index 14 all values are at least 9. Put m=n−3 and c=m−Q(m−1), d=m−Q(m−2), so Q(c)+Q(d)=u. Put B=Q(c+1), e=a+Q(b−1)−u−1, j=n−2−u. Two shifted rows give
```
Q(j)   = n−b−B,       j−Q(j)     = b+B−u−2,
Q(j+1) = n−a−Q(b−1), (j+1)−Q(j+1) = e.
```
These deficits are nonnegative by legality. In particular u≤a+Q(b−1)−1. Both a and b are at most 14 since their positive values sum to at most 8, and b≥2. Their finite list gives 0≤e≤2 and u≤11. Consequently 14<j+2<n. Apply the recurrence one more time, now **at the earlier row j+2**:
```
Q(j+2)=Q(1+e)+Q(b+B−u).
```
Here Q(1+e)≤2, so the second lookup returns at least 7. The first such address is 12 (values at 9,10,11 are all 6); hence B≥12+u−b. Over the initial parent list, b≤8 and u≥9, so B≥13. If c≤14, its successor value B is at most 10. Hence c>14 and Q(c)≥9. Since Q(d)>0 and u≤11, this forces u=10 or 11, and the seven triples in the header follow by enumeration. They sharpen B≥12+u−b to B≥17.

Moreover Q(c) is 9 or 10 and Q(d) is 1 or 2. Since d≥2 by legality, d is 2 when Q(d)=1 and 3 when Q(d)=2. This gives Q(n−5)=n−3−d, proving the second near-diagonal mark; the u=10 cases are exact diagonal hits there. Through index 17 the only 9 or 10 at c>14 occurs at 15,16,17, with successor values 9,10,11. Thus the required Q(c) is a repeat after index 17. The next test is whether repeats of 9 and 10 with oversized successors can occur before the first late value at most eight; the gate does not exclude them.

## Exact finite read

```js
const q=[0,1,1];
for(let i=3;i<=32;i++){
 const a=i-q[i-1],b=i-q[i-2];
 if(Math.min(a,b)<1||Math.max(a,b)>=i)throw Error("legality");
 q[i]=q[a]+q[b];
}
if(q.slice(15).some(x=>x<=8)||q.slice(1,12).some(x=>x>=7))throw Error("prefix");
const out=[];
for(let a=1;a<=14;a++)for(let b=2;b<=14;b++)if(q[a]+q[b]<=8)
 for(let u=9;u<=a+q[b-1]-1;u++){
   const e=a+q[b-1]-1-u;
   if(e>2||u>11||b>8)throw Error("raw row cap");
   if(u>=10)out.push([a,b,u,12+u-b]);
 }
if(JSON.stringify(out)!=="[[8,5,10,17],[10,2,10,20],[10,3,10,19],[11,2,10,20],[11,2,11,21],[11,3,10,19],[11,3,11,20]]")throw Error("gate");
```
