# Rank three: quadrangles close the second beyond-RS boundary

The [odd-field tangent triangle](https://github.com/eliottcassidy2000/math/blob/6da94e930f9d25d0c740b307336863e25875bfbe/research/project11-odd-rank-three-two-beyond-rs-fixed-tangent-triangle.md) gives the fixed side at distance q+1. The adaptive side is now exact as well, including the two-lie split that the [line finisher](https://github.com/eliottcassidy2000/math/blob/4d65d40969b23543c7a28efbc3153c7a1a699e91/research/project11-odd-field-beyond-rs-one-adaptive-finisher.md) did not cover.

- At target distance **q+1**, for every prime power q≥3 and every split 2e+s=q, the exact fixed/adaptive prices are **q+4 / q+3 completed labels**.
- At target distance **q+2**, the exact fixed price is **q+5** for every q≥3. The adaptive price is **q+4 for every split** when q is odd and q≥7, or even and q≥8. The three small-field exceptions are exactly (q,e,s)=(3,2,0),(4,2,1),(5,3,0): each needs q+5 adaptive labels as well. All other splits at q=3,4,5 attain q+4.

Prices in physical reads multiply by r+1 at the shortest phase allowance. The lower bound on adaptive reads is the [label-completion Singleton bound](https://github.com/eliottcassidy2000/math/blob/5870c6196da796b3dc33cd073b923999ff4944c5/research/project11-minimal-phase-mixed-faults-mds-regime.md); for fixed reads, one below either claimed optimum would be an arc of size q+3, impossible by counting the q+1 lines through any member of an arc. These are finite chart results.

## Counting genuinely new labels off a small secant arrangement

For a quadrangle of four arc points the six secants have four triple concurrence points (its vertices) and three simple crossings of opposite sides. Their union has size 6(q+1)−8−3=6q−5. For five arc points, ten secants have five fourfold concurrence points and fifteen simple crossings; away from the vertices no three can be concurrent, as that would require six distinct endpoints. Thus this union has size 10(q+1)−15−15=10q−20.

For four marked conic points, the unqueried points off **all** their secants number (q−3)²: subtract the union and the q−3 other conic labels from q²+q+1. For five marked conic points this similarly gives (q−5)². For four marked hyperoval points the analogous number is (q−2)(q−4). These counts concern fresh physical labels, not just the complements of the secants.

## Fixed constructions

At distance q+1 in odd characteristic use Cauchy's conic and three tangent-linked points. In even characteristic take a hyperoval and two points on an external line. All lines through the two added points contain no old marks; other lines meet the hyperoval in at most two marks and contain at most one new mark. External lines exist since there are binom(q+2,2) secants, no tangents, and q²+q+1 lines.

At distance q+2, in even characteristic take a hyperoval and **three** new points on an external line. Every line meets the bank in at most three points. In odd characteristic take a conic, three points on an external line L, and one more point P outside L and the conic. Choose P on a tangent (and outside L); its positive number of tangents is even since q+1 is even and secants contribute two each. Thus at least (q+3)/2≥3 lines through P are nonsecant. Choose the three marks of L as intersections with three of those lines. The only line with three new marks is L itself, which is external; a line joining P to a new point of L contains at most one conic point; all other lines contain at most one new and two old. This yields q+5 selected points with line cap three.

## How the adaptive complement works

On the old arc bank let its distance be Δ, let F=2e+s, and let t denote the surviving nonzero replies and s' the actual erased labels. For each possible departure let κ be its mismatch count on the surviving positions, w its original weight, and L=t+κ+s'−w its slack. In an ambiguous transcript Δ≤w≤t+κ+s'≤F. A changed nonzero reply costs at least one slack unit; a change of a nonzero reply to zero costs two. Between a genuine and this departing candidate the residual errors and erasures together can hide at most F−(t+κ+s')≤F−Δ−L of the new differences.

If t≥2 and F−Δ≤2, the line through two nonzero observed labels supplies k=F−Δ+1 fresh probes whenever it has k unused points on which the reported pair is nonzero (it has at least q−2). No departure can vanish at both endpoints, which would cost four slack. A candidate matching both endpoints has k nonzero new values; otherwise it has at least k−1, and its residual allowance fell by at least one. In the **tight** case t+κ+s'=Δ the candidate has minimum weight, with its two zero marks among the observed unerased zeros, and both inputs have only F−Δ faults left between them. Consequently it suffices to choose F−Δ+1 fresh points outside the secants determined by those zero marks.

### Distance q+1, odd fields

Begin with the q+1 conic labels (Δ=q−1). The erasure-only and one-lie cases are already covered by the [fresh erasure law](https://github.com/eliottcassidy2000/math/blob/ce2c48ef08a88c3d8a05b872dae75c29c543fda7/research/project11-hidden-covector-all-erasure-budgets-matroid.md) and the [full-support two-check law](https://github.com/eliottcassidy2000/math/blob/4b35fb1a24e818ce4af62d6039491641bab3766a/research/project11-minimal-phase-mixed-one-lie-beyond-MDS.md). For e≥2, t≥e−1. If t≥2 the line rule gives two probes (q≥5 in this case). Otherwise e=2,t=1, necessarily s'=s and κ=e, so the case is tight. Exactly four unerased conic labels reported zero. The quadrangle count (q−3)² provides the needed two probes, even at q=5.

### Distance q+1, even fields

Begin with the q+2 hyperoval (Δ=q), so an ambiguous transcript has spent all faults on both sides. At e≥2 use the line through two nonzero replies; at e=1 there are only three possible pairs of zero marks, and the complement of their three lines has ≥(q−2)q points of which at most q are old. At e=0 there is one candidate direction after two surviving zero replies. This always supplies one fresh honest probe. Thus the entire second boundary is exact even at q=4.

### Distance q+2, odd fields q≥7

Begin again with the conic (Δ=q−1), now allowing three extra probes. For e=0 or 1 use the preceding general laws. For e≥2 and t≥2 use the line rule. The other cases have t≥e−2, so:
- **e=2,t=0**, or **e=2,t=1,s'=s−1**: the case is tight with four observed zero marks. Choose three fresh points by the quadrangle count.
- **e=3,t=1**: the case is tight with five observed zero marks; (q−5)²≥4 gives the required three fresh points.
- **e=2,t=1,s'=s**: there are three observed zero marks and one nonzero mark P. For candidates with κ=1 the case is tight, so avoid the three secants of the zero triangle. On the conic tangent at P each secant excludes at most one point, leaving at least q−3≥4 fresh choices. Other candidates have κ=2 and residual allowance at most one. They cannot vanish at P (that would cost two units of slack, but at most one is available), so at most one of the three chosen points can vanish for them. Thus they differ on at least two new replies, as required.

### Distance q+2, even fields q≥8

Begin with the hyperoval (Δ=q) and use the line rule for t≥2. For e=0 or 1 use the general bounds. The only remaining case is e=2,t=1, which is tight with four observed zeros. There are (q−2)(q−4) usable points by the hyperoval quadrangle count, more than the two needed.

Archive parallels: [the arithmetic quadrangles](https://github.com/eliottcassidy2000/math/commit/aee156580e5715eb8718b6d4d09bec4ccd1fbc16) use the incidence of opposite-side crossings as a marked read; [the projective blocking comparison](https://github.com/eliottcassidy2000/math/blob/98ab3fd4d0bcf94f471ffe173adbee51521a9a4d/research/project11-polynomial-calibration-anti-griesmer-first-beyond-q.md) distinguishes hiding one omission from hiding an entire support; [fresh pencil rails](https://github.com/eliottcassidy2000/math/blob/484070f37c046728a9558c372d8e03583199016e/research/project11-pinned-27-links-194-fresh-zero-test.md) similarly avoid the predictable fixed labels at the final read. The new geometry concerns a small candidate list, not a reconstruction of the source arithmetic lift.

## The remaining small fields at the third boundary

The erasure-only and one-lie splits are already covered for q=3,4,5. For q=5,e=2,s=2 the odd-field three-finisher proof also works: every tight case with four zero marks has (q−3)²=4 fresh choices. In the loose case t=1,s'=s, use the **secant** through the one nonzero observed conic point P and one of the three zero conic points Z, rather than the tangent at P. Of the three forbidden secants of the zero triangle, two meet the chosen line at Z (already old); the third excludes at most one further point. The chosen line has four fresh points before that exclusion, leaving the required three. P is nonzero on every loose candidate, so the same at-most-one-zero argument applies. Hence q=5,e=2,s=2 attains nine.

The three remaining cases fail at q+4. The following exact completed-label minimax recurrence proves failure. A mask for budget j represents all inputs consistent with exactly j wrong replies, while erasures are tracked separately. A search state is terminal iff it contains only one verdict. A genuine and departing candidate with t₀,t₁ remaining lies can share any next t₀+t₁ non-erased replies by assigning each discrepancy to one of them; erase first if needed. This is the only early impossibility prune. Each scalar form is treated as a projective physical label and used at most once. A false return from the search is an exact lower bound (not a time cutoff). The raw phase lower bound follows because a label can be simulated with r initial matching answers, then the entire scalar error on its completing phase. The fixed q+5 constructions above give the matching upper bounds.

```js
function feasible(q,e,s,depth){
 const P=[],V=[],prod=q===4?(a,b)=>{let z=0;for(;b;b>>=1){if(b&1)z^=a;a<<=1;if(a&4)a^=7;}return z;}:(a,b)=>a*b%q;
 const plus=q===4?(a,b)=>a^b:(a,b)=>(a+b)%q;
 for(let j=0;j<q**3;j++){let w=[],u=j;for(let i=0;i<3;i++){w.push(u%q);u=Math.floor(u/q);}V.push(w);if(w.find(Boolean)===1)P.push(w);}
 const F=(1n<<BigInt(V.length))-1n,N=F^1n,full=(1n<<BigInt(P.length))-1n;
 const Q=P.map(a=>{const l=Array(q).fill(0n);V.forEach((x,j)=>{l[a.reduce((z,b,i)=>plus(z,prod(b,x[i])),0)]|=1n<<BigInt(j);});return l;});
 const memo=new Map;
 const pc=x=>{let r=0;for(;x;x&=x-1n)r++;return r;};
 function win(U,z,mask,k){
  const v=U.findIndex(x=>x&1n),w=U.findIndex(x=>x&N);
  if(v<0||w<0)return true;
  if(Math.min(k,pc(mask))<=z+2*e-v-w)return false;
  const key=[...U,z,mask,k].join();if(memo.has(key))return memo.get(key);
  for(let j=0;j<P.length;j++)if((mask>>BigInt(j))&1n){
   const R=mask^(1n<<BigInt(j));
   if(z&&!win(U,z-1,R,k-1))continue;
   if(Q[j].every(b=>win(U.map((x,i)=>(x&b)|(i?(U[i-1]&(F^b)):0n)),z,R,k-1))){memo.set(key,true);return true;}
  }
  memo.set(key,false);return false;
 }
 const U=Array(e+1).fill(0n);U[0]=F;
 return win(U,s,full,depth);
}
for(const [q,e,s,k] of [[3,2,0,7],[4,2,1,8],[5,3,0,9],[2,1,0,5],[2,1,1,6]])if(feasible(q,e,s,k))throw Error([q,e,s]);
```

## Binary supplement

The q≥3 limitation at the second boundary matters. In the Fano plane (q=2), at distance three the fixed price is six (hyperoval plus two points from the external line), adaptive is five for two erasures only, but one wrong reply without erasures needs six. At distance four the fixed price is seven (the entire plane), adaptive is six for three erasures only, but one wrong reply plus one erasure needs seven. The two additional instances in the replay exclude five and six respectively on the noisy branches; the fresh-phase erasure formula supplies the erasure-only values. This accounts for the binary edge case without applying a three-or-more-field bound to it.
