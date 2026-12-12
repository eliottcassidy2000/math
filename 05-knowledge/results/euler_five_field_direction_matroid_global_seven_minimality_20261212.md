# Seven directions are necessary for the F5 matroid–Smith failure in every ambient dimension

The [seven-direction pair](https://github.com/eliottcassidy2000/math/commit/e83bca13605a8d1adaf088a67594cde47ac631f7) and [dimension-three minimality check](https://github.com/eliottcassidy2000/math/commit/71f957af752beb6399c9edffac6ba8e53c2de1e0) raise a sharper question: could six directions already fail if they span four or more dimensions? **No.** Thus seven is the global minimum in F5, not simply the minimum on the 125-point board.

By [ambient inflation](https://github.com/eliottcassidy2000/math/commit/ea34b4ba5aefefee2944c2da718b29afcaf216f5) we may work in the span of the directions; later ambient dimensions multiply all invariant factors by the same power, with rational rank and trivials fixed by size. Ranks at most three are already covered by the cited result. In higher rank with at most six columns there is only one case besides basis or corank-one configurations, which are projectively unique up to relabeling: rank four with exactly six columns.

Dualize the rank-four matroid to rank two on six labels. The representation is at most six projective points on the six-point line P¹(F5), with possible repetitions and loops. Since the primal has no parallel or zero directions, in the dual every parallel class has at most s−3 points, where s is the number of nonloops (its complement in the nonloops is a cocircuit, hence at least three). If there are at most three distinct projective positions, sharp 3-transitivity of PGL₂ makes the representation unique. For four, five, or six distinct positions:
- With five distinct positions, there is a unique orbit of such subsets, and the stabilizer of the omitted point acts transitively on the other five. Thus at most one duplicated position contributes no extra orbit. Six positions are unique.
- Four positions are complementary to a pair, so their unweighted support is unique. Its stabilizer has order eight and acts as D8 on the four positions (the Klein four plus an extra harmonic reflection). It is transitive on positions, so a single repeated position, even of multiplicity three, introduces no new representation type.
- Only multiplicities (2,2,1,1) leave two types, from adjacent versus opposite repeated positions. Here there are six nonloops. Loop positions and equal multiplicity labels can be permuted, since we only count Smith factors.

Use dual representatives
```
A*: (10),(10),(01),(01),(11),(14)
B*: (10),(10),(11),(11),(01),(14).
```
Their rank-four primal duals have projective columns
```
A: 4044,1000,0441,0100,0010,0001
B: 4013,1000,0441,0100,0010,0001.
```
These come directly from solving the two dual row equations and taking the four free coordinates as the primal basis. Both have augmentation numerator Smith valuations (15,9,0,600) in bins 0,1,2,≥3 mod125. In each case the gluing group is (Z/125)^15 ⊕ (Z/25)^9. Thus even the sole potentially exceptional six-direction matroid has identical Smith factors in its two projectively distinct forms.

Replay the last finite check:
```js
function smith(V,p,d){const m=p**(d-1),n=p**d;const xs=Array.from({length:n},(_,x)=>Array.from({length:d},(_,i)=>Math.floor(x/p**i)%p));const ds=xs.map(x=>V.map(v=>x.reduce((s,z,i)=>s+z*v[i],0)%p));
const A=ds.map(x=>ds.slice(1).map(y=>(m+x.reduce((s,z,i)=>s+Number(z===y[i])-Number(z===0),0))%m));
const u=Array.from({length:m},(_,i)=>{if(i===0)return d-1;let r=0;while(i%p===0){r++;i/=p;}return r;});const h=Array(d).fill(0);
for(let k=0;k<n-1;k++){let a=-1,b=-1,r=d-1;for(let i=k;i<n;i++)for(let j=k;j<n-1;j++)if(u[A[i][j]]<r){a=i;b=j;r=u[A[i][j]];}if(a<0){h[d-1]=n-1-k;break;}h[r]++;[A[k],A[a]]=[A[a],A[k]];for(let i=0;i<n;i++)[A[i][k],A[i][b]]=[A[i][b],A[i][k]];const z=p**r,sub=m/z;let inv=1;while(inv*(A[k][k]/z)%sub!==1)inv++;for(let i=k+1;i<n;i++){const t=(inv*A[i][k]/z)%sub;for(let j=k;j<n-1;j++)A[i][j]=(A[i][j]-t*A[k][j]+sub*m)%m;}}
return h;}
const A=[[4,0,4,4],[1,0,0,0],[0,4,4,1],[0,1,0,0],[0,0,1,0],[0,0,0,1]];
const B=[[4,0,1,3],[1,0,0,0],[0,4,4,1],[0,1,0,0],[0,0,1,0],[0,0,0,1]];
for(const D of [A,B])if(smith(D,5,4).join()!=="15,9,0,600")throw Error("Smith mismatch");
```

This sharpens the count-versus-arrangement axis: using a new dimension offers a genuine cross-ratio ambiguity already at six directions, but that ambiguity does not yet affect the integral output. Seven are necessary before the pairing can detect it.
