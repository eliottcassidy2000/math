# The full movement histogram of minimum-total balanced tree orders

[Hardy's movement theorem](https://github.com/eliottcassidy2000/math/blob/2c45c6cd1d6a5940a4074f5434b8c736a235c624/research/hardy-tree-balanced-reveal-phase-sharp-movement.md) shows that at minimum total changes, the coordinates are independently phased digit clocks with arbitrary fixed permutations of each digit alphabet. This note counts **all** peak/multimove pairs in that equality class. It refines the [all-window information criterion](https://github.com/eliottcassidy2000/math/blob/615b279d9f8086ac1a0f500dc90a682003db498a/research/heraclitus-tree-leaf-digit-reversal-robust-reveal-order.md) without adding assumptions about reconstruction noise.

Let d≥2, n≥3 and N=d^n. For phase r_j the j-th coordinate changes exactly on entry into t≡r_j modulo d^(j−1). The root always changes. A named-time phase configuration chooses one residue at every depth ℓ=1,…,n−1 of a residue tree. The clock-label permutations multiply counts by (d!)^n.

**Full exact histogram.** Start with occupation state C=(1), a single residue of occupancy zero. On extending the modulus by d, replace every C_i by d C_i. Choose a class of occupancy i in d C_i ways and move one from that class to occupancy i+1. Sum multiplicities across identical new vectors. At the final depth n−1:
```
peak = 1 + max{i:C_i>0},
multimoves = d Σ_(i≥1) C_i.
```
Each previous residue splits into d classes with the same membership in all earlier move classes. Choosing the new phase increments exactly one child's occupancy. Thus the recurrence loses no information needed for either statistic and counts each phase tuple exactly once.

For 81 leaves (d=3,n=4), the whole table before multiplication by 6⁴ is
```
(peak,multimoves) : phase configurations
(2,39):270    (3,36):216    (3,30):162    (3,27):54    (4,27):27
```
The two optimal counts among named, fixed-label orders are 349,920 and 69,984. The binary depth-four table after multiplying by 16 is (2,14):128, (3,12):384, (3,10):256, (3,8):128, (4,8):128.

**Closed counts for the two sharp pairs.** Put
```
P_d(k) = ∏_(ℓ=1)^k [ d^ℓ − (d^ℓ−d)/(d−1) ].
```
Peak two means the chosen residue cylinders at depths 1,…,n−1 are pairwise disjoint. At depth ℓ the previously selected disjoint cylinders occupy Σ_(j<ℓ)d^(ℓ−j) classes, giving P_d(n−1) choices. For the (3,N/d) optimum all later non-root moves must be inside the second coordinate's phase. Within that subtree the later cylinders must be pairwise disjoint. There are d choices of the subtree and P_d(n−2) choices inside it. These formulas count optima within the minimum-total equality class, not phase orders with extra total moves.

**Exact check.** Direct enumeration compared all 4,997 phase configurations for d=2,3,4 and n=2,3,4, including every configuration at 81 leaves and all 4,096 at 256 leaves. The independent count uses the residue of every named time, not the occupancy recurrence.

```javascript
function dp(d,n){
 let S=new Map([["1",{c:[1],w:1}]]);
 for(let l=1;l<n;l++){const R=new Map();for(const {c,w} of S.values()){
  const D=c.map(x=>x*d);D.push(0);
  for(let i=0;i<D.length-1;i++)if(D[i]){
   const E=D.slice();E[i]--;E[i+1]++;while(!E.at(-1))E.pop();
   const k=E.join(),old=R.get(k);R.set(k,{c:E,w:(old?.w??0)+w*D[i]});
  }
 }S=R;}
 const out={};for(const {c,w} of S.values()){const k=c.length+","+(d*c.slice(1).reduce((a,b)=>a+b,0));out[k]=(out[k]??0)+w;}
 return out;
}
function brute(d,n){
 const b=Array.from({length:n-1},(_,j)=>d**(j+1)),r=[],out={};
 function rec(k){if(k<b.length){for(let i=0;i<b[k];i++){r[k]=i;rec(k+1);}return;}
 let peak=0,multi=0;for(let t=0;t<d**n;t++){let s=1;for(let j=0;j<b.length;j++)s+=+(t%b[j]===r[j]);peak=Math.max(peak,s);multi+=+(s>=2);}
 const key=peak+","+multi;out[key]=(out[key]??0)+1;
 }rec(0);return out;
}
let checked=0;
for(let d=2;d<=4;d++)for(let n=2;n<=4;n++){
 const a=dp(d,n),b=brute(d,n);
 if(Object.keys(a).length!==Object.keys(b).length||Object.keys(a).some(k=>a[k]!==b[k]))throw Error([d,n]);
 checked+=Object.values(a).reduce((x,y)=>x+y,0);
}
if(checked!==4997)throw Error("phase census");

```

The transfer is the nested residue structure of the modular-table and marked-tournament clocks; what the window reads is distinct from the cost of changing its named coordinates. This gives a finite combinatorial distribution, not a stronger tree-reconstruction threshold.
