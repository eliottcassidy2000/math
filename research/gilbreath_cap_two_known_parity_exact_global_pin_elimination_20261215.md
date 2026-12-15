# A cap-two Gilbreath row with known parity has an exact global pin solver

This combines [the full-hull top-height law](https://github.com/eliottcassidy2000/math/blob/0cbbfd978cc4e2b30acbd5da92372b6073ccdef7/research/gilbreath_top_height_binary_hull_exact_cooling_law.md), [the cap-two streaming state](https://github.com/eliottcassidy2000/math/commit/352f1006226578b5214557c62e7abe787976b8b2), and [the global binary Pascal syndrome](https://github.com/eliottcassidy2000/math/blob/e6d471164cae93e88806973a8e52628fb89eddaf/research/gilbreath_exact_global_binary_screen_by_pascal_syndrome_20261215.md). The key difference is that the seed **need not be binary**. It must be capped at 2 in the chosen units, and its parity tape must already be known. For example, the parity of a supplied capped row of the actual prime half-gap table can be obtained by Lucas from the original gap tape without knowing its integer heights. It does not follow that such a uniform cap exists on the entire infinite tape.

## Exact constraints, counts and forced cells

Write p_j for the prescribed seed parity. If p_j=1 then seed height is exactly 1; if p_j=0 let b_j∈{0,1} record whether it is 2 rather than 0. A pinned later cell is allowed to have any subset of {0,1,2} as its possible values.

- If the cell's *full* source hull touches any p_j=1, it cannot equal 2 by the top-height law. Its value is exactly the XOR of the p_j on the Lucas support. Test the pin against that constant and add no unknowns.
- Otherwise the hull lies in a single contiguous even run. Its value is 2 times the XOR of the b_j on the Lucas support. A pin allowing both 0 and 2 imposes nothing; allowing neither is impossible; allowing one gives one affine XOR equation in that run.

These constraints are both necessary **and sufficient** for all the cell pins simultaneously. Every solution of the systems determines an actual seed tape, and folding that tape gives exactly the checked heights. Eliminate separately on each maximal even run. If M even seed slots are unspecified and the sum of the run ranks is R, the number of compatible seeds is exactly 2^(M−R), unless a contradiction is found. A conflicting XOR of pins is an explicit certificate of no solution. A further all-even cell is forced precisely when its Lucas row lies in the row span of the pins in its own run, assuming feasibility; a mixed cell is always forced by parity. The equations on different runs do not couple, even if many observed cones overlap across the separating odd leaves.

In particular if a nonbinary cap-two row and its parity are certified, no widening of a pair ribbon is needed to decide joint consistency of *unary* height pins down the entire finite cone. This does not treat unspecified seed parity or general non-unary relations between two pins. It is not a proof of a cap-two row on the infinite prime array or of the first-column conjecture.

## Checks

Exhaust all ternary words of lengths 1–8 and compare every cell with the two-case formula: 317,388 cells. Then for 2,000 supplied eight-bit parities and finite pin families with arbitrary allowed subsets, compare the exact affine count with brute force over original ternary tapes. All counts agree. The script uses compact bit masks because its test length is at most eight, not as a restriction on the theorem.
```js

let loops=0,pinned=0;let rnd=11;const draw=n=>((rnd=(Math.imul(rnd,1664525)+1013904223)>>>0)>>>9)%n;
function positions(i,d){const a=[];for(let s=d;;s=(s-1)&d){a.push(i+s);if(!s)return a;}}
function ratio(S,p){
 const y=S.reduce((z,i)=>z^p[i],0);return y;
}
function tri(row){const out=[row];while(row.length>1){row=row.slice(1).map((x,i)=>Math.abs(x-row[i]));out.push(row);}return out;}
function parityModel(p,pins){
 let cols=p.map((v,i)=>v?0:1<<i),piv=new Map(),odd=false;
 for(const [d,i,mask] of pins){
  const S=positions(i,d),mixed=p.slice(i,i+d+1).some(Boolean);
  if(mixed){if(!(mask&(1<<ratio(S,p))))odd=true;continue;}
  const m=mask&5;if(!m){odd=true;continue;}if(m===5)continue;
  let a=S.reduce((z,j)=>z^cols[j],0),b=(m===4?1:0);
  while(a){const j=31-Math.clz32(a);if(!piv.has(j)){piv.set(j,[a,b]);break;}let [x,y]=piv.get(j);a^=x;b^=y;}
  if(!a&&b)odd=true;
 }
 return odd?0:2**(p.filter(x=>!x).length-piv.size);
}
const memo=[];
for(let n=1;n<=8;n++)for(let i=0;i<3**n;i++){
 let a=[],u=i;for(let k=0;k<n;k++){a.push(u%3);u=Math.floor(u/3);}
 const p=a.map(x=>x%2),T=tri(a);
 for(let d=0;d<n;d++)for(let k=0;k<n-d;k++){
  const S=positions(k,d),m=p.slice(k,k+d+1).some(Boolean);
  const expected=m?ratio(S,p):2*S.reduce((z,j)=>z^(a[j]/2),0);if(T[d][k]!==expected)throw Error("layer");loops++;
 }
 if(n===8)memo.push([p.join(""),T]);
}
for(let t=0;t<2000;t++){
 const p=Array.from({length:8},()=>draw(2)),W=[];
 for(let i=0;i<2+draw(10);i++){const d=draw(8);W.push([d,draw(8-d),1+draw(7)]);}
 const expected=memo.filter(([v,T])=>v===p.join("")&&W.every(([d,i,m])=>m&(1<<T[d][i]))).length;
 if(expected!==parityModel(p,W))throw Error("pins");pinned++;
}
console.log({loops,pinned});
```
