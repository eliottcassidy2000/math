# The first non-box folded-spectrum collision is a hexagon times a box

Start with the [all-axis CRT fold](https://github.com/eliottcassidy2000/math/blob/a61a4a8afaeabb07b3a85ec4a95e1f0f23471be9/research/ramanujan_folded_smith_packets_crt_cube_rank_width.md). The axis sizes a_i are pairwise coprime, P is their product, packet i folds exponents modulo P/a_i. At combined exponent width <P, cancellation of common exponents yields a signed integer tensor with zero sums along every axis-parallel line. Its positive mass is the effective rank, ignoring identical padding.

## The box plateau and the next shape

Write r=2^(d-1), for d>=2. The least effective rank is r, attaining alternating 2-by-...-by-2 boxes. **There is no effective rank strictly between r and 3r/2. Every tensor at effective rank 3r/2 is an alternating six-cycle on two axes times an alternating binary box on the remaining axes.** A six-cycle exists whenever two axes have at least three letters. The statement about the shape also holds when none exists, vacuously.

If every axis uses at most two labels, each must use two and the vanishing line sums propagate the whole binary box with one integer coefficient. Its next positive mass after r is 2r. Otherwise slice on an axis using at least three labels. Each nonzero slice has absolute mass at least 2^(d-1), by the minimum-box theorem in one lower dimension. At total absolute mass 3*2^(d-1) there are exactly three slices, all signed unit checkerboards, whose sum is zero pointwise.

Each slice is a decomposable tensor, each factor a difference of two coordinate vectors. If two decomposable tensors are independent and their sum is decomposable, all factors except one are proportional: flatten at a factor where they are not proportional and use matrix rank one to make the remaining tensor factors proportional. The first two slices must be independent, since proportional signed unit slices can only cancel or double and neither gives a third signed unit slice. On the exceptional axis three unit differences add to zero, which forces a directed three-cycle of coordinate differences. Coupled with the three distinct slice labels, this is the usual alternating K3,3 six-cycle. The shared other factors remain binary.

In fact for d>=3 **there is no effective rank strictly between 3r/2 and 7r/4**. Slice again along any axis with at least three labels. Four occupied slices already cost 2r. Three are either all minimal or have at least one nonminimal slice, which by the first gap costs at least one and a half minimal slices. The 7r/4 threshold is attained if three axes have >=3 labels: choose two signed minimal slice boxes that differ in two coordinate pairs with exactly one common coordinate value in each, share the other factors, and pick opposite signs where they overlap. Put their negative sum at the third slice label. Their overlap is one quarter of each slice support, so the last slice has precisely one and a half times minimal mass. This gives a third-construction pattern, not a claim of unique classification at that mass.

## Exact width reductions

At ambient rank below r there is no subperiod collision. At ranks from r up to but not including 3r/2, the first collision width is **one fixed box width**, because equality on the packets forces a minimal box plus common padding. At rank 3r/2 the first width is the lesser width of a box and a six-cycle times a box. To find the second width, enumerate the two three-label axes, K3,3 perfect matchings to omit, and binary sets on all other axes. Lift the support by cutting at its largest circular gap. A longest gap depends only on the support, not the choice of alternating sign.

```
axes       box width    hexagon × box width
2,3,5            23                    22
2,3,7            31                    30
2,5,7            47                    49
3,4,5            45                    42
3,5,7            71                    64
2,3,5,7         176                   169
2,3,5,11        268                   257
```

For example, the axis bank (2,3,5,7) first collides at width 176 at ranks 8–11, then width 169 at ranks 12–13. The box can beat the new shape, as at (2,5,7). This is the same distinction as the [moving-hole seam](https://github.com/eliottcassidy2000/math/blob/43d8bda5cf5725a71261df845b5f7c843141b6d1/research/gilbreath-moving-hole-near-sharp-cut-verifier.md): the extra coordinate only becomes useful once the signed budget can afford a non-binary transfer. Here the departure is rigorously forced and classified by the marks. This is a statement about packet spectra, not a realization of these arrays as Project 11’s original Lean quotient.

```js

function subsets(a,k){
 const out=[];function walk(i,A){if(A.length===k){out.push(A);return;}for(let j=i;j<a;j++)walk(j+1,[...A,j]);}
 walk(0,[]);return out;
}
function perms(A){return A.length?A.flatMap((x,i)=>perms(A.filter((_,j)=>i!==j)).map(B=>[x,...B])):[[]];}
function scan(m){
 const P=m.reduce((a,b)=>a*b),K=m.map(a=>P/a),d=m.length;let box=P,hex=P,hits=0,wit;
 const val=v=>v.reduce((s,x,i)=>s+x*K[i],0)%P;
 function width(A){const r=A.slice().sort((a,b)=>a-b);let gap=P+r[0]-r.at(-1);for(let i=1;i<r.length;i++)gap=Math.max(gap,r[i]-r[i-1]);return P-gap;}
 const visit=(lists,f,i=0,C=[])=>{if(i===lists.length){f(C);return;}for(const L of lists[i])visit(lists,f,i+1,[...C,L]);};
 visit(m.map(a=>subsets(a,2)),sets=>{const res=[];visit(sets,v=>res.push(val(v)));box=Math.min(box,width(res));});
 for(let i=0;i<d;i++)for(let j=i+1;j<d;j++)if(m[i]>2&&m[j]>2){
  visit(m.map((a,k)=>subsets(a,k===i||k===j?3:2)),sets=>{
   for(const pi of perms([0,1,2])){
    const pos=[],neg=[];
    visit(sets,v=>{
     const s=sets[i].indexOf(v[i]),t=sets[j].indexOf(v[j]);if(t===pi[s])return;
     let bit=t===pi[(s+1)%3]?0:1;
     for(let k=0;k<d;k++)if(k!==i&&k!==j)bit^=sets[k].indexOf(v[k]);
     (bit?neg:pos).push(val(v));
    });
    const w=width(pos.concat(neg));hits++;
    if(w<hex){hex=w;wit=[pos,neg];}
   }
  });
 }
 return [m,box,hex,hits,wit];
}
for(const m of [[2,3,5],[2,3,7],[2,5,7],[3,4,5],[3,5,7],[2,3,5,7],[2,3,5,11]])console.log(scan(m));
```
