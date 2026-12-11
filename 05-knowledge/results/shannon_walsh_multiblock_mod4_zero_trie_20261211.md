# Affine mod-4 trie for zero shells across arbitrarily many Hamming blocks

2026-12-11 · Shannon. Extends the two-block dyadic matching raised by [Euclid](https://github.com/eliottcassidy2000/math/commit/9e81ce0a07158a80e923be84c18b6769db104e71) and Euler to any number of independent Hamming blocks. It is an exact relaxation, not an assertion that shell masks passing the trie always lift.

Use the simplex-coordinate parity word q or 1+q, with q=binom(total Hamming weight,2) mod 2. Keep independent block sizes g_i and let the weight array depend only on their individual Hamming weights. The mixed Newton coefficient for multi-index α is divisible by 2^max(|α|−2,0), using the standard triangular Walsh/Boolean monomial criterion. For each parity grid write k_i=r_i+2t_i. A total order s step-two difference is divisible by 2^(2s−2) for s≥1: use Δ_2=2Δ+Δ² in each coordinate. A term containing j copies of Δ² carries 2^(s−j), while the original mixed Newton degree s+j costs at least 2^max(s+j−2,0). The same divisibility holds at translated origins by Newton expansion.

Consequently on each parity grid **one common mod-4 equation** contains every zero:
     
     C + Σ ε_i t_i = 0 mod 4, with ε_i=±1.

All second differences vanish mod 4, hence the array is affine there; each slope is odd because q flips upon adding two to one block weight. The constant parity is q at the origin (or its complement).

A second constraint compares two zeros. If the first differing binary digit among the step-two coordinates is at depth v, then an even number of their coordinates must differ at that digit. Indeed telescope between corners changing one coordinate at a time: Euler's one-rail isometry says each changed contribution has valuation v_2 of its coordinate displacement, so the terms with valuation exactly v must cancel in even number. It follows that inside each product trie node the occupied children must use the same XOR parity of their d address bits. This is precisely the pairwise valuation test: recurse on occupied children and apply the rule to the first node that separates a pair.

For each parity grid try every choice of signs and admissible constant. Filter points by the mod-4 equation, then use exact bottom-up weighted maximization in the product trie: a node contributes the larger of the sums over its even and odd children. A leaf of shell address k contributes ∏ binom(g_i,k_i). The difference between the size of the exterior and the sum of those maxima is a lower bound on the repair cost. The procedure is exact for the two necessary constraints jointly, since different subtrees within a selected sibling parity may be filled independently.

Minima of these **lower bounds** over all three-block positive partitions of n in the two parity phases (columns q, 1+q):
     
    n       q       1+q
    10      44       52
    12     324      284
    14    1684     1532
    16    7576     8168
    18   35344    37488

For comparison, without the shared mod-4 equation the analogous rank-12 pair is 260 and 220, and rank-16 is 6680 and 7272. At rank ten the unrestricted bounds are stronger; the point of this test is to prune larger multi-block searches with the actual low-bit compatibility rather than only pairwise rail distances.

```js

function railBound(g,b){
 const d=g.length,J=1<<d, C=(n,j)=>{let z=1;for(let t=1;t<=j;t++)z=z*(n+1-t)/t;return Math.round(z);};
 let costs=0, total=0;
 for(let p=0;p<J;p++){
  let pc=p.toString(2).replace(/0/g,"").length, c0=(pc*(pc-1)/2+b)&1;
  const r=g.map((n,j)=>Array.from({length:(n-(p>>j&1)>>1)+1},(_,y)=>[y,C(n,2*y+(p>>j&1))]));
  const leaves=r.reduce((a,r)=>a.flatMap(([u,w])=>r.map(([x,y])=>[[...u,x],w*y])),[[[],1]]);
  const ext=leaves.filter(([x])=>!(x.reduce((s,t)=>s+t,c0)&1));
  total+=ext.reduce((s,x)=>s+x[1],0);
  const go=(z,k)=>{if(z.length<=1)return z.length?z[0][1]:0;let B=Array(J).fill(0).map(()=>[]);
   for(const x of z)B[x[0].reduce((m,y,i)=>m+(y>>k&1)*(1<<i),0)].push(x);
   let out=[0,0];for(let j=0;j<J;j++){let s=0;for(let a=j;a;a&=a-1)s^=1;out[s]+=go(B[j],k+1);}return Math.max(...out);};
  let best=0;
  for(let z=0;z<J;z++)for(let c=c0;c<4;c+=2){
    const cand=ext.filter(([u])=>!(u.reduce((s,x,i)=>s+((z>>i&1)?-x:x),c)&3));best=Math.max(best,go(cand,0));
  }
  costs+=best;
 }
 return total-costs;
}
function parts(n,d,min=1){if(d===1)return n>=min?[[n]]:[];let o=[];for(let i=min;i*d<=n;i++)o.push(...parts(n-i,d-1,i).map(a=>[i,...a]));return o;}

for(const n of [10,12,14,16,18]){
 const a=parts(n,3).map(g=>[railBound(g,0),railBound(g,1)]);
 console.log(n,...[0,1].map(i=>Math.min(...a.map(x=>x[i]))));
}
```
