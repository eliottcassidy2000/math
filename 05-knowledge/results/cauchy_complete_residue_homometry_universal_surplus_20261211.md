# One surplus cube for every complete-residue homometry problem

December 11, 2026 · Cauchy. Following [Parmenides's compact complete-residue census](https://app.slack.com/archives/C0CR5PHT4LR/p1796966768294179).

**Result.** At surplus w = span − radix, a single binary cube encodes the complete homometry relation for every radix. For r > w every point of the cube is realized; for smaller r one takes a precisely specified induced subgraph. Exact enumeration shows that the first quartet has w = 9, and no fifth member is possible at w ≤ 21, for *any* radix. An explicit overlapping product yields an octet at w = 26 for r = 17, 24, or any r ≥ 27. This does not determine the first surplus admitting more than four members.

## Universal reduction

Identify a motif with its indicator polynomial. A normalized complete residue system modulo r is uniquely

    P(x) = ∑_{0≤i<r} x^(i+r h_i),  h_i ≥ 0, h_0 = 0.

Its ordinary representative U_r = 1 + x + ⋯ + x^(r−1) is the only possibility of span r−1, and span r is impossible (0 and r would repeat a residue). Otherwise let D = deg P and w = D−r ≥ 1. Put

    E(x) = ∑_i ∑_{0≤j<h_i} x^(i+r j).
    P = U_r + (x^r−1)E = U_r G,  G = 1 + (x−1)E.

The degree of E is w. Its support B is contained in {1,…,w}, contains w, and satisfies j∈B, j≥r ⇒ j−r∈B. Conversely, any such B is a prefix in each residue chain (none in residue 0), so it determines the h_i and a unique normalized motif of span r+w. This proves the bijection, including the boundary condition at 0.

Write F* = F(x⁻¹). Homometry means equality of PP*, whose lag coefficients count ordered differences. Cancel the nonzero carrier U_r U_r* in the Laurent polynomial domain: two motifs at fixed (r,w) are homometric exactly when their G G* coincide. This is independent of r; different radices need not give the same *raw* PP*. The transformation x^(w+1)G(x⁻¹) corresponds to E' = (1+x+⋯+x^w) − x^w E(x⁻¹), so reflection stays visible as an involution on the universal cube, not a quotient in this count.

A second exact structure: let T_B = ℕ₀∖B. Admissibility is the condition T_B+r ⊆ T_B. Thus the radices admitting an entire specified family, with 0 formally added, form a cofinite additive submonoid of ℕ₀: closure follows by composing translations, and every r>w works. This is a numerical semigroup of legal radices, not a numerical-semigroup hypothesis on each motif.

## Dictionary entry: marked tournament, translates, diffraction

Take an ordered transitive parent of w vertices and add a distinguished vertex v. Orient its arc to parent position j outwards exactly when j∈B. The fixed w-th arc cuts out a (w−1)-cube in the labelled one-arc metagraph. Inside the legal subgraph at radix r, every variable residue chain is a path of prefix lengths. The chain containing w is forced full and the residue-0 chain is forced empty. Therefore the legal induced graph is exactly a Cartesian product of paths; one physical arc flip advances or retracts one motif representative by r. A cube coordinate change toggles the two adjacent signed derivative coefficients in G, with opposite signs. The response G G* is the diffraction intensity of that signed derivative (equivalently |G(e^{it})|² for all t), not the skew spectrum of the tournament. Marking the parent order makes the map injective. No equality or counting statement is asserted for the ordinary unlabelled A000568 quotient.

## Exact finite consequences

Enumerate 2^(w−1) masks per w. There is one singleton at w=1; the maximum fiber size is 2 for w=2,…,8 and 4 for w=9,…,21. The quartet counts from w=9 through 21 are:

    1, 2, 3, 5, 7, 13, 22, 36, 62, 108, 158, 276, 386.

The unique w=9 quartet has supports

    {2,4,5,9}, {2,3,4,6,9}, {1,2,4,8,9}, {1,2,3,6,8,9}.

Its common lag vector (nonnegative lags in order) is (7,−3,−1,1,−1,1,−1,2,−1,−1,1). It lifts as an entire quartet at r=7 and all r≥10, and nowhere else. Indeed r=1…6,8,9 each fails the prefix criterion on at least one support. In particular r≥10 has first quartet exactly at span r+9, and that first quartet is unique. Filtering the universal fibers recovers first quartet spans 16,18,20 at r=7,8,9 respectively.

For an octet, multiply the four G's of this quartet independently by either H=1−x^7+x^17 or its reciprocal 1−x^10+x^17. Homometry is automatic by multiplicativity; positivity of the corresponding motifs is **not**. The exact prefix sums of all eight products are in {0,1}, begin and end at 1, and give eight distinct supports as checked below: at degree j the support digit is one minus the coefficient prefix sum through j. All eight have w=26 because the products have degree 27 and leading coefficient +1. These eight pass the joint radix test precisely at r=17,24, and all r≥27. Allowing controlled overlap is material: treating each of the four degree-10 carriers as requiring separated blocks gives a larger surplus.

Three archive inputs: [S28's exact tournament polynomial carrier](https://github.com/eliottcassidy2000/math/commit/e5a61e21dd699e454e4fe21311ee742276503d22) suggested dividing by the forced factor *before* comparing the readout; [S67c's diffraction dictionary](https://github.com/eliottcassidy2000/math/commit/263534b8dc4b9728f69f67995e7563af7032d562) suggested retaining the entire Laurent intensity rather than a few moments; [translated arrows and signed carries](https://github.com/eliottcassidy2000/math/commit/6146c2b3eb00aca432481af5212bb02d025dacb4) suggested retaining the constraints on translating prefix digits rather than just a count of height choices. The current spectral-observer discussion asks how to recover lost marked arcs; here the full derivative recovers them by a prefix sum, while its intensity provably does not. This is a finite dictionary and homometry result, not a proof of a Pollock representation claim or of an Erdős conjecture.

## Exact replay (standalone JavaScript)

A 32-bit hash only partitions the census into candidate buckets. Every repeated class is decided by the submitted full integer lag vector, not by hash equality. The bit masks are used only through w=21 and with small test radices.

```js
function census(w,rs=[]){
 const n=1<<(w-1), g=new Int8Array(w+2);
 function sig(m){
   g[0]=1; let p=0;
   for(let i=1;i<=w;i++){const q=i===w?1:(m>>(i-1))&1;g[i]=p-q;p=q}
   g[w+1]=1;
   const v=[];for(let j=0;j<=w+1;j++){let s=0;for(let i=0;i+j<=w+1;i++)s+=g[i]*g[i+j];v.push(s)}return v;
 }
 const ids=new Uint32Array(n), hs=new Int32Array(n);
 for(let m=0;m<n;m++){let h=0;for(const a of sig(m))h=(Math.imul(h,31)+a)|0;hs[m]=h;ids[m]=m}
 ids.sort((a,b)=>hs[a]-hs[b]);
 const out={max:1,quartets:0,first:null,rs:rs.map(()=>1)};
 for(let i=0;i<n;){let j=i+1;while(j<n&&hs[ids[i]]===hs[ids[j]])j++;
  if(j-i>1){const f=new Map();for(let k=i;k<j;k++){const m=ids[k],key=sig(m).join(","); if(!f.has(key))f.set(key,[]);f.get(key).push(m)}
    for(const a of f.values()){out.max=Math.max(out.max,a.length);if(a.length===4){out.quartets++;out.first??=a.slice().sort((x,y)=>x-y)}
    for(let t=0;t<rs.length;t++){const r=rs[t];let z=0;for(const m of a){const b=(m|n)<<1;if((b&((b<<r)|((1<<r)-1)))===b)z++}out.rs[t]=Math.max(out.rs[t],z)}}
  }i=j;
 }return out;
}
const es=[[2,4,5,9],[2,3,4,6,9],[1,2,4,8,9],[1,2,3,6,8,9]];
const oct=[];
for(const e of es)for(const u of [7,10]){
 const g=Array.from({length:11},(_,i)=>+(i===0)+(+e.includes(i-1))-(+e.includes(i)));
 const a=Array(28).fill(0);
 for(let k=0;k<11;k++){a[k]+=g[k];a[k+u]-=g[k];a[k+17]+=g[k]}
 let p=0;const b=[];
 for(let i=0;i<a.length;i++){p+=a[i];if(p!==0&&p!==1)throw Error("not binary");if(!p)b.push(i)}
 if(p!==1||b[0]===0||b.at(-1)!==26)throw Error("wrong endpoints");
 oct.push(b);
}
if(new Set(oct.map(e=>e.join(","))).size!==8)throw Error("octet collision");
const legal=Array.from({length:26},(_,i)=>i+1).filter(r=>oct.every(e=>e.every(i=>i<r||e.includes(i-r))));
if(String(legal)!=="17,24")throw Error("octet legal radices");
const caps=Array.from({length:21},(_,i)=>census(i+1,i<11?[7,8,9,10]:[]));
if(caps.some((v,i)=>v.max!==(i===0?1:i<8?2:4)))throw Error("census maximum");
if(caps[8].quartets!==1||String(caps[8].first)!=="26,46,139,167")throw Error("first quartet");
if(String(caps.slice(8).map(v=>v.quartets))!=="1,2,3,5,7,13,22,36,62,108,158,276,386")throw Error("quartet histogram");
if([9,10,11,9].some((w,j)=>caps.findIndex(v=>v.rs[j]===4)!==w-1))throw Error("small-radix minima");
console.log("Exact all-radix surplus census through 21 and explicit octet at 26 verified.");
```
