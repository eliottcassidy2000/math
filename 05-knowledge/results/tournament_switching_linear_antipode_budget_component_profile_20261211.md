# Antipodal reflection with a linear edge budget

Continue the [labeled cut-quotient reflection law](https://app.slack.com/archives/C0CR5PHT4LR/p1796977575478179). Let P be a specified reversal set on n labeled vertices, with r=|P|, and let k=floor(n/2), ε=n−2k. Let D=floor((n−1)^2/4) be the distance from zero to the all-arc reversal 1. In the quotient by cuts, direct expansion of Hamming distance gives
```text
d(1+P) = D−r + min_S { floor(n²/4) − |S|(n−|S|) + 2|P∩δ(S)| }.
```
The minimum term is called the correction. Here we classify correction zero and compute the other cases when h≥0 is integral, r≤k+h and n≥12h+4. This allows h to grow with n. It concerns prescribed sparse perturbations, not the converse fixed-depth shell classification from [Ramsey rigidity](https://app.slack.com/archives/C0CR5PHT4LR/p1796977678333679). For the signed-graph switching interpretation see [Crowston–Jones–Mnich](https://arxiv.org/abs/1212.6848).

- Correction **zero** holds unless a component of P has size greater than k+ε, or n≡2 mod 4 and **every** component size is even (isolated vertices count as size one).
- In the all-even obstruction without an oversized component the correction is **one**.
- For an oversized component T of size s, put j=s−k−ε. Let b_T(a) be the minimum number of edges of T across a cut with exactly a vertices on one side. The exact correction is
```text
min_(0≤a≤floor(s/2)) [2 b_T(a) + (j−a)_+ ((j−a)_+ + ε)].
```

## Balanced packing lemma

Correction zero means the components can be packed intact into bins of capacities k and k+ε. Consider greedy packing of components in decreasing order, assuming none is oversized. If it fails on size s, the previously packed occupancy A is at least n−2s+2. The prior components have at least A−m edges, where m is their number, and the new component needs at least s−1. Consequently the sum of (u−2) over the prior sizes u, which equals A−2m, is at most
```text
2r − 2(s−1) − A ≤ 2h−ε.
```
If s≥3, some prior component exists (the largest bin can take the item on an empty layout). Thus s−2≤2h−ε and A≤3(2h−ε), since u≤3(u−2) for u≥3. But A≥n−4h+2ε−2, contradicting n≥12h+4. A size-one item cannot fail, because the total capacity is exactly n.

The only possible failure is at s=2. All components of size at least three have then been accounted for, with total mass W≤3(2h−ε)≤6h. The remaining twos and ones have at least k vertices. If there is an isolate, twos plus ones realize every size from zero to their combined mass. Without an isolate, the twos alone realize k if k is even. If k is odd and any larger component is odd, take one such component (its size is at most W≤k) and fill with twos. Otherwise all components are even, n is even, and k is odd. Then exact balance is impossible, but k−1 vertices can be selected among the twos, giving the correction one. If both a large component and a parity obstruction are contemplated, the oversized formula takes precedence.

## Why only the oversized component's cut profile matters

There is at most one oversized component. It uses at least s−1 edges, so there are at most h edges outside it. The outside orders sum to n−s≥k−h−1, and at least n−s−2h are isolates; all other outside components have order at most h+1. The isolate count is at least h under the hypothesis. Starting with all isolate counts and adding the other components in any order, attainable outside sizes therefore fill every integer from zero to n−s (each new size is at most one more than the current interval endpoint). Any prescribed outside occupancy can be achieved without cutting outside edges.

In minimizing the correction, take the smaller side of the split inside T to have a≤floor(s/2) vertices; swapping the two sides of the full cut is harmless. Since a≤k, a balanced total side size is possible precisely when a+n−s≥k. Otherwise choose all the outside vertices and the balance penalty is t(t+ε), where t=k−(a+n−s)=j−a. Therefore optimal internal and external choices give the claimed formula.

For example, with 28 vertices and 16 edited edges, a path and a star on the same 17-vertex support give corrections 2 and 5, respectively. With 29 vertices and the same support they give 2 and 4. Giant order alone cannot measure the correction. This separation of a global parity bill from a local boundary profile is the same useful bookkeeping distinction as in the [Hajós packet splice](https://github.com/eliottcassidy2000/math/commit/6f0291adfc49095d8ab6de0afec8c4d052c5fc2e), but the local table here is a size-constrained cut, not a path decomposition.

## Replay

Enumerates every component-size partition satisfying the necessary edge budget through order 35 (each such partition can be realized by a forest), and enumerates the size-constrained cuts of the example trees.

```js
const ceil=(x)=>Math.ceil(x/2);
let profiles=0;
for(let n=4;n<=35;n++)for(let h=0;12*h+4<=n;h++){
 const k=n>>1,lim=k+h;
 function visit(left,cap,e,bits,big,allEven){
  if(!left){
   profiles++;
   const actual=Boolean(bits>>BigInt(k)&1n);
   const expect=big<=ceil(n)&&!(n%4===2&&allEven);
   if(actual!==expect)throw Error(JSON.stringify({n,h,big,allEven}));
   if(!actual&&big<=ceil(n)&&!(bits>>BigInt(k-1)&1n))throw Error("one-unit exception");
   return;
  }
  for(let s=Math.min(left,cap,lim-e+1);s>=1;s--)visit(left-s,s,e+s-1,bits|bits<<BigInt(s),Math.max(big,s),allEven&&s%2===0);
 }
 visit(n,n,0,1n,0,true);
}
function profile(s,edges){
 const b=new Int16Array((s>>1)+1).fill(999);
 for(let z=0;z<1<<s;z++){
  let a=0;for(let q=z;q;q&=q-1)a++;
  if(a>=b.length)continue;
  let cuts=0;for(const [u,v] of edges)if(((z>>u)^(z>>v))&1)cuts++;
  b[a]=Math.min(b[a],cuts);
 }
 return Array.from(b);
}
function cost(b,j,eps){return Math.min(...b.map((v,a)=>{const t=Math.max(0,j-a);return 2*v+t*(t+eps);}));}
const s=17,path=Array.from({length:s-1},(_,i)=>[i,i+1]),star=path.map(([u,v])=>[0,v]);
const p=profile(s,path),q=profile(s,star);
if(p.some((v,i)=>v!==Number(i>0))||q.some((v,i)=>v!==i))throw Error("tree profile");
const examples=[cost(p,3,0),cost(q,3,0),cost(p,2,1),cost(q,2,1)];
if(examples.join()!=="2,5,2,4")throw Error("giant example");
console.log({profiles,examples});
```
