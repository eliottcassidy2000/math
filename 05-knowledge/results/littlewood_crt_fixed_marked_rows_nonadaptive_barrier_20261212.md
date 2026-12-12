# Fixed marked CRT rows can need one third of the alphabet

Given the complete pair profile I_B(h)=|B ∩ (B−h)| of an unknown bank B in F_p, a raw marked row at h means all the counts T_B(h,k)=|{x:x,x+h,x+k ∈ B}| as k varies. This is the [physical marked collision read](https://github.com/eliottcassidy2000/math/commit/913b35384f1ba0778e30edd9ee81c1ceb7d9920a) after subtracting known pair terms. Compare choosing row addresses before *any* pair data with choosing one after the pair profile. The difference is linear, even for three-point banks:

**For p≥7, the minimum number of fixed raw rows that works for every three-point bank is p/3+O(1). The same holds for banks missing exactly three points. One row chosen after the pair profile suffices in either class.** In particular every universal fixed-row design for arbitrary banks has a p/3−O(1) lower bound. This does not price transformed frequency columns, or rows selected after observing pair data.

## Sparse exact reduction: an additive triangle blocker

A row at −h is a reindexing of the row at h, and h=0 is already known. Take one row per chosen sign class and let S be the symmetric set of omitted nonzero shifts.

For a three-point bank which is not an arithmetic progression, every nonzero ordered difference occurs at most once: a repeated difference among three points would give an arithmetic progression. At a shift that occurs, the intersection has one point x, and the full row is the indicator of B−x. If the shift does not occur, the row is all zero. For an arithmetic progression, the pair profile identifies the step up to sign by the nonzero difference of multiplicity two; its bank is already known up to translation.

Consequently the fixed design works exactly when S does not contain all the differences of any non-progression triple. In the contrary case B and −B have the same pair profile and all chosen rows are zero. They cannot be translates: a reflection preserving an odd three-point set fixes one point and swaps the other two around it, making an arithmetic progression. Adaptive selection just chooses a shift of pair multiplicity one when the bank is not a progression.

For completeness, a triple with repeated difference cannot wrap into another case at p≥7. If S has the stated property, then for each a∈S
```
S ∩ (S+a) ⊆ {−a, 2a, a/2},
```
since any third vertex x in the intersection makes the triangle with vertices 0,a,x and all differences in S. An arithmetic progression is the only allowed triangle, and these are its three possible middle-point cases. If a,2a∈S for some a, then the three translates S, S+a, S+2a have each pair overlap at most three. Thus |S|≤(p+9)/3. If there is no such a, S is genuinely sum-free, by symmetry and the same intersection bound. [Cauchy–Davenport](https://doi.org/10.1112/jlms/s1-10.37.30) gives |S|≤(p+1)/3 in this case (and the empty case is immediate). Conversely S={x∈{0,…,p−1}:p/3<x<2p/3} is symmetric and sum-free, with size p/3+O(1). The exact design cost is (p−1−max |S|)/2, hence the claimed asymptote.

Inclusion–exclusion gives
```
T_(B^c)(h,k) = p−3|B|+I_B(h)+I_B(k)+I_B(k−h)−T_B(h,k).
```
The pair profiles also determine each other. Thus the obstruction is not limited to sparse banks with empty 11 intersections: for their dense complements all inspected 11 intersections are positive, but the 00 intersections are empty.

## All four physical cells can be nonempty and still conceal the phase

The preceding obstruction is stronger asymptotically, but leaves one cell empty at each queried row. In contrast, for **any** prescribed k distinct nonzero shifts H, if p>6(k+1) and p−1>3(k+1)^2(2k+1), there are nontranslated banks with identical pair profiles and identical full marked rows throughout H, yet all four edge cells at each of those shifts are nonempty.

Set D={0}∪H, F=(D−D)+({0}∪H∪(−H)). Choose t≠0 with jt∉F for j=1,2,3: the forbidden union has at most 3|F| residues. For A={0,t,3t}, compare B=A+D and C=(−A)+D. Because F is symmetric and contains D−D these sums are direct. The stronger exclusion using ±H means that an h-edge cannot cross between different A translates of D (nor between different −A translates). Thus for D_h={d∈D:d+h∈D} we get B∩(B−h)=A+D_h, and analogously for C. Pair profiles agree by the [direct-sum homometry identity](https://arxiv.org/abs/1412.7676). The raw row, expressed through crossed reads, is
```
T_B(h,k) = Σ_(e∈D_h,d∈D) I_A(k+e−d),
```
unchanged by reflecting A. So all four cell reads also agree by inclusion–exclusion. The 11 cell has size 3|D_h|>0 since 0,h∈D. The 01 and 10 cells each have size 3(|D|−|D_h|)>0 since a proper D cannot be invariant under h. The 00 cell has size at least p−6|D|>0.

There is no translation B→C. Cancel 1_D in the cyclic convolution, using that every Fourier coefficient of a nonempty proper 0/1 bank at prime p is nonzero: for a nontrivial character a zero would make its degree ≤p−1 coefficient polynomial proportional to 1+X+⋯+X^(p−1). Cancellation would make A and −A translates, although {0,t,3t} is not an arithmetic progression for p≥7. This extends the [single prescribed row construction](https://github.com/eliottcassidy2000/math/commit/20e05f8b804d17a25e9f84b6d58e0b196ae44d7f) in a different direction: the row addresses can be arbitrary and simultaneous.

Example: p=331, H={1,7,29}, t=16, D={0,1,7,29}. Each tested row has edge cell sizes (310,9,9,3), and all 331 counts in each row agree. The replay below also checks the triple equivalence and enumerates the exact small-prime blockers; p=7,11,13,17,19,23,29,31,37 give fixed costs 1,2,3,4,5,6,8,9,11.

```js
function census(p) {
 const mod=x=>((x%p)+p)%p, n=(p-1)/2, rep=x=>Math.min(mod(x),mod(-x))-1;
 const forb=new Set(), triples=[];
 for(let a=1;a<p;a++)for(let b=a+1;b<p;b++){
   if(mod(2*a)===b||mod(2*b)===a||mod(a+b)===0)continue;
   const mask=(1<<rep(a))|(1<<rep(b))|(1<<rep(b-a));
   forb.add(mask);triples.push([a,b]);
 }
 let largest=0;
 for(let m=0;m<(1<<n);m++){
   if([...forb].some(t=>(m&t)===t))continue;
   let size=0;for(let x=m;x;x&=x-1)size+=2;
   largest=Math.max(largest,size);
 }
 const tr=(B,h,k)=>B.filter(x=>B.includes(mod(x+h))&&B.includes(mod(x+k))).length;
 const eq=(B,C)=>B.some(b=>C.every(x=>B.includes(mod(x+b-C[0]))));
 let rows=0;
 for(const [a,b] of triples) {
   const X=[0,a,b], Y=X.map(x=>mod(-x));
   if(eq(X,Y))throw Error("reflection");
   for(let h=1;h<p;h++){
     const good=X.filter(x=>X.includes(mod(x+h))).length===1;
     const dist=Array.from({length:p},(_,k)=>tr(X,h,k)!==tr(Y,h,k)).some(Boolean);
     if(good!==dist)throw Error("row");
     rows++;
   }
 }
 const middle=Array.from({length:p},(_,x)=>x).filter(x=>3*x>p&&3*x<2*p).length;
 return [p,n-largest/2,largest,middle,rows];
}
function allCells(p,H) {
 const mod=x=>((x%p)+p)%p, D=[...new Set([0,...H])], shifts=[0,...H,...H.map(h=>-h)];
 const F=new Set(D.flatMap(d=>D.flatMap(e=>shifts.map(h=>mod(d-e+h)))));
 const x=Array.from({length:p-1},(_,i)=>i+1).find(x=>[1,2,3].every(j=>!F.has(mod(j*x))));
 if(!x)throw Error("x");
 const B=[0,x,3*x].flatMap(a=>D.map(d=>mod(d+a)));
 const C=[0,-x,-3*x].flatMap(a=>D.map(d=>mod(d+a)));
 const tr=(B,h,k)=>B.filter(x=>B.includes(mod(x+h))&&B.includes(mod(x+k))).length;
 if(B.some(b=>C.every(x=>B.includes(mod(x+b-C[0])))))throw Error("translate");
 if([0,...H].some(h=>Array.from({length:p},(_,k)=>k).some(k=>tr(B,h,k)!==tr(C,h,k))))throw Error("row");
 return {p,H,x,B,C,counts:H.map(h=>{const i=tr(B,h,0);return [p-2*B.length+i,B.length-i,B.length-i,i];})};
}
console.log([7,11,13,17,19,23,29,31,37].map(census));
console.log(allCells(331,[1,7,29]));
```

**Next test.** Determine max |S| exactly, or find the least fixed row set for all banks rather than just the three-point boundary. In particular the p/3 lower bound for all banks should not be read as a matching upper bound.
