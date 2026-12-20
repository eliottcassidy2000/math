# Counting all shortest routes through the Gold32 bridge register

The [minimal bridge register](https://github.com/eliottcassidy2000/math/blob/a6884d2b0b5cd0805273769d138170e8b6f134da/research/elliptic-gold32-minimal-geodesic-bridge-register.md) always offers a shortest cross-component route with one relaxed order. That does **not** mean every shortest route uses exactly one. Here is the exact distribution of routes by number of relaxed orders, in the induced 42- and 84-vertex registers. This note uses only the three block-order families of the cited result.

Rename (340,543,1564,782,603,1865) as (a,b,c,d,e,f). With an optional final pair g,h, the three families are
```
small:  [a,b] c d [e,f]
bridge: a c b d [e,f]
large:  [a,c,d] [b,e,f]
```
Square brackets denote free permutation. The six-label graph is the base, and the eight-label graph is its Cartesian product with the two orientations of g,h.

For a small endpoint S and large endpoint T, let δ indicate that b currently precedes a in S. Let u and v be the orders of (e,f) in S and T. Define L(w) to be the number of geodesics inside the large component from (a c d b w) to T. If the two block Kendall distances are d₁,d₂, then
```
L(w)=choose(d₁+d₂,d₁) · 2^[d₁=3] · 2^[d₂=3].
```
The reversal of a three-element block has two geodesics, all other orders one, and the block swaps can interleave freely.

Write a polynomial in z where z counts *additional* bridge orders after the first. The base polynomial is (A+Bz), with
```
B = [u ≠ v] L(v)
A = L(u) + (1+δ) B.
```
The comparison of b with c and d must be corrected in that fixed order, so a shortest route enters the register once and leaves it once. If the orientation of (e,f) changes, the correction is either in the large component, before entering the register (in either order relative to correcting a,b when δ=1), or inside the register. The three cases account for L(u), (1+δ)B and Bz. If the orientations agree, no correction is necessary. No shortest route can reverse a corrected comparison.

When the tail orientations agree, the polynomial is unchanged. If they disagree, let d be the base distance. A base shortest route with j register edges has d+1 possible positions for the tail swap, and j+1 of those positions lie on the register. The lifted polynomial is therefore
```
dA + [A+(d−1)B] z + 2B z².
```

### Exact counts

Across the 144 base endpoint pairs, the counts for one and two relaxed orders are **1,434 and 260**, respectively. Across the corresponding 144 pairs with one fixed opposite tail orientation, the counts for one, two and three relaxed orders are **10,338, 3,040 and 520**. The maximum is **140** geodesics for a six-label pair, or **1,400** for an eight-label pair. An example is S=bacdef and T=dcafeb: among the 1,400 opposite-tail geodesics, **1,080** use one relaxed order, **280** use two, and **40** use three.

This separates minimum bridge inventory from path multiplicity: the [distance census](https://github.com/eliottcassidy2000/math/blob/8622beaa6dcf39efe2b8a6fe41b01fd256724662/research/euler-gold32-relaxed-order-shortest-path-census.md) certifies reachability, whereas the orientation-specific path series measures how many shortest routes use extra bridge states. It says nothing about new curve ranks or other lane families.

```js
const P=a=>a.length?[...a].flatMap((x,i)=>P(a.slice(0,i)+a.slice(i+1)).map(y=>x+y)):[""];
const K=(a,b)=>{let n=0;for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++)n+=+(b.indexOf(a[i])>b.indexOf(a[j]));return n;};
const C=(n,k)=>{let v=1;for(let i=0;i<k;i++)v=v*(n-i)/(i+1);return v;};
function formula(s,t){
 const a=+(s[0]==="b"),f=s.slice(4),g=t.indexOf("e")<t.indexOf("f")?"ef":"fe",d1=K("acd",t.slice(0,3)),d=K(s,t);
 const after=x=>{let d2=K("b"+x,t.slice(3));return C(d1+d2,d1)*(d1===3?2:1)*(d2===3?2:1);};
 const B=f===g?0:after(g),A=after(f)+(1+a)*B;
 return [[A,B],[d*A,A+(d-1)*B,2*B]];
}
const S=P("ab").flatMap(x=>P("ef").map(y=>x+"cd"+y)),T=P("acd").flatMap(x=>P("bef").map(y=>x+y)),B=["acbdef","acbdfe"];
for(let xy of [0,1]){
 let A=[...S,...T,...B].flatMap(s=>xy?[s+"gh",s+"hg"]:[s]), isB=s=>B.includes(s.slice(0,6)), adj=A.map(s=>A.filter(t=>K(s,t)===1));
 let I=new Map(A.map((x,i)=>[x,i]));
 for(let s of S)for(let t of T){
  let a=s+(xy?"gh":""),b=t+(xy?"hg":""),W=A.map(x=>K(x,b)).map((d,i)=>[d,i]).sort((x,y)=>x[0]-y[0]),F=A.map(()=>[0,0,0]);F[I.get(b)][0]=1;
  for(let [d,i] of W)if(d)for(let j of adj[i].map(x=>I.get(x)))if(K(A[j],b)===d-1){let c=+(isB(A[i])&&isB(A[j]));for(let p=0;p+c<3;p++)F[i][p+c]+=F[j][p];}
  let want=formula(s,t)[xy];if(!xy)want.push(0);if(String(want)!==String(F[I.get(a)]))throw Error([a,b,want,F[I.get(a)]])
 }
}console.log("144 core pairs and 144 tail-opposite pairs checked");
```
