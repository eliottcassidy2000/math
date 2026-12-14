# A first late Q≤8 must sit after two earlier, disjoint crash stencils

Use the ordinary Hofstadter Q recurrence with legal positive addresses. For h=8,10,15 let τ_h be the first index **after 512** with Q≤h, when it exists. **If τ_8 exists, then τ_15 and τ_10 exist first, with**
```
τ_15 + 14 ≤ τ_10,     τ_10 + 12 ≤ τ_8.
```
At each τ there are two downward charges on its last five steps. Taken together, the three disjoint five-step windows have downward variation at least
```
2(τ_15 + τ_10 + τ_8) − 176.
```
This is a deterministic necessary condition, not a nonoccurrence theorem.

The input is the [two-sided deficit gate](https://github.com/eliottcassidy2000/math/commit/8f3f741681a72455623c8c15f555a2fabe5f1192), which we use for the *specific* first address c at row n−3, not just an unspecified rebound somewhere earlier. The [first-late crash proof](https://github.com/eliottcassidy2000/math/commit/c5517f8fba75906b9b3c703295877630282b379e) supplied the two distinct downward moves. The [stopped variation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/hofstadter-q-downward-variation-and-permanent-holes.md) motivates summing over disjoint windows rather than treating overlapping increments as independent.

## An earlier timestamp, not just an earlier low value

The last checked indices with Q≤8,10,15 are respectively T=14,17,26. The two-sided test, in the h=8 and h=10 rows, eliminates c≤T; in the surviving branch, c is the first address at row n−3. For h=8 it has Q(c)∈{9,10} and Q(c+1)≥20; for h=10 it has 11≤Q(c)≤15 and Q(c+1)≥23. The replay below checks that no such pair starting after the corresponding T and at or before 512 occurs, reading Q(513) for the final possible successor. Thus each c is genuinely later than 512, not a re-use of a low number in the initial seed.

Since c=n−3−Q(n−4) and Q(n−4)>h, we have c≤n−h−4. So τ_10≤c≤τ_8−12 from h=8, and τ_15≤c≤τ_10−14 from h=10. In particular their final five-step windows are disjoint. This iteration stops here: the h=15 gate alone can point to a checked early rebound (for instance 16 followed by 20), so it does not force another late timestamp by this argument.

## Correlated drop constants

At a marked return n=τ_h with h=8,10,15, let a,b be its ordered final parent addresses, u=Q(n−3), and c,d the two ordered addresses for u. The shifted read bounds u by V=a+Q(b−1)−1. The two-sided certificate again eliminates c≤T for each of these three thresholds, so Q(c)>h. The bound V≤2h+1 excludes both parents of u lying after T. Thus 2≤d≤T and V−Q(d)>h.

Downward variation from n−5 to n−3 is at least Q(n−5)−Q(n−3)=n−3−d−u, while the last step loses n−a−Q(a)−Q(b). The first and last losses are disjoint. Instead of maximizing their offsets independently, maximize
```
3+d+V+a+Q(a)+Q(b)
```
over the same tuple a,b,d with Q(a)+Q(b)≤h and V−Q(d)>h. This gives constants 36,53,87 for h=8,10,15, hence the sum 176. These are exact maxima for this finite necessary address test; they are not claimed sharp for actual realizable late returns.

```js
const q=[0,1,1];
for(let i=3;i<=513;i++){
 const a=i-q[i-1], b=i-q[i-2];
 if(a<1||b<2||Math.max(a,b)>=i)throw Error("illegal prefix");
 q[i]=q[a]+q[b];
}
const out=[];
for(const [h,K,B] of [[8,10,20],[10,15,23],[15,0,0]]){
 const T=q.slice(1,513).findLastIndex(x=>x<=h)+1;
 if(K)for(let c=T+1;c<=512;c++)
  if(q[c]>h&&q[c]<=K&&q[c+1]>=B)throw Error("timestamp");
 let M=0;
 for(let a=1;a<=T;a++)for(let b=2;b<=T;b++){
  const y=q[a]+q[b],V=a+q[b-1]-1;
  if(y>h)continue;
  if(V>2*h+1)throw Error("two late parents");
  for(let d=2;d<=T;d++)if(V-q[d]>h)M=Math.max(M,3+d+V+a+y);
 }
 out.push([h,T,M]);
}
if(JSON.stringify(out)!=="[[8,14,36],[10,17,53],[15,26,87]]")throw Error("cost table");
```
