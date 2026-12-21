# Exactly three translations for a near-square irrational rectangle; 82 for the 24-cell construction

The [four-net-shift diagonal adjustment](mondrian-24-cell-tesseract-153-net-translations.md) can be replaced by a simpler optimal three-translation cut. Combining three reflected copies with the previous nine-shift 24-cell wrap gives **82 distinct net shifts**, improving the explicit 153 construction. The known lower bound6 for the undeformed 24-cell/tesseract remains.

## Three actual translations, and optimality for irrational t

For 1/2<t<1 let P=[0,1]²,Q=[0,t]×[0,1/t]. Slice along w=x+t y, so moves parallel to (1,−1/t) preserve w. The source and target have the same longitudinal slice widths. For 0≤w≤t both x-intervals are [0,w]; for t≤w≤1 the source interval is [w−t,w], the target [0,t]; and for 1≤w≤1+t they are [w−t,1] and [w−1,t]. In the middle region wrap x modulo t (since 1−t<t); in the last region shift the whole interval by t−1. Thus exactly three polygonal pieces, with translation vectors:
```
label 0: (0,0),                 source x≤t, x+ty≤1
label 1: (−t,1),                source x≥t, x+ty≤1
label 2: (t−1,1/t−1),           source x+ty≥1
```
Their slices prove exact coverage and disjoint interiors. All three positive-area pieces occur. Arbitrary common affine charts preserve the translation-only nature of the cut.

For irrational t, two distinct shifts cannot suffice. Subtract the first shift; the integral move group Γ has rank≤1 over Q if there are at most two. In the group ring of R²/Γ, the signed directional endpoint measures of equal translated pieces must agree, by additive telescoping. For the two rectangles this gives
```
(1-X^a)(1-X^b) = X^z(1-X^c)(1-X^d),
a=e1, b=e2, c=t e1, d=t^(-1)e2
```
where z is the target corner relative to source. If one product vanishes, one factor must vanish: with neither a nor b trivial, the coefficient at the identity of (1-X^a)(1-X^b) is positive. Thus Γ contains one full side vector of each rectangle, impossible in rank1 since they are rationally independent. If nonzero, no positive term cancels a negative term. Match the positive endpoint multisets and, by using the opposite target corner if necessary (negating both c,d), match z to0 in the quotient. Matching the negative endpoints then forces a−εc,b−εd or a−εd,b−εc into Γ, ε=±1. The same-axis pair is real-independent, and the cross-axis pair has irrational proportionality −εt, so both are Q-independent. This contradicts rank1. Thus the three-translation number is exact (in the stated parallel orientation, allowing placement changes).

## Three reflected copies in the 24-cell

Euler's [nine-shift box wrap](euler-mondrian-24-cell-nine-wrap-box-construction.md) converts the normalized 24-cell P to [−1,1]³×[0,1]. Set t=2^(−1/4), β=t^(-1)−1. On each of the three axis pairs (1,4),(2,4),(3,4), use the three-label rectangle cut above **reflected in the vertical coordinate**. The normalized vertical input to the region test is y'=1−Y; lengths are changed by (t,1/t) as before, while the actual vertical move in units of the current height is β−dy, where dy=(0,1,β) for labels (0,1,2). Therefore the update to the next vertical coordinate is Y←t(Y+β−dy). Height and horizontal widths at the end all equal2t.

There are at most9·3³=243 candidate net labels. In each initial orthant keep source modulus coordinates u_i,v∈[0,1], Σu_i+v≤2, and express the three region choices as affine bounds on u_i in the common variable v. The exact quartic feasibility procedure from the [153-move construction](mondrian-24-cell-tesseract-153-net-translations.md) now yields only **82 net labels and 130 orthant-stage cells**, with per-orthant counts:
```
0 14
1 8
2 9
3 6
4 11
5 7
6 9
7 7
8 8
9 6
10 6
11 7
12 7
13 7
14 7
15 11
```
No floating-point test is used in this certificate. The physical shifts are distinct: each horizontal component δ_i+2 times its label's first component uniquely determines δ_i and that label (coefficients of t are 0,−2,+2). Thus the 82 retained labels need not be merged further; they give the stated upper bound whether or not degeneracy is discarded. Sharpness for unrestricted dissection is not claimed.

## Replay modifications

Use the exact integer algebraic arithmetic, root sign bracket, linear forms L, LA, LS, LM, and feasible routine in the previous 153-move replay. Replace its region array and orthant loop with:
```js
let regions=[{label:0,dy:Z},{label:1,dy:O},{label:2,dy:beta}],full=new Set(),cells=0;
for(let mask=0;mask<16;mask++){
 let sigma=Array.from({length:4},(_,i)=>(mask>>i&1)?1:-1),lower=sigma[3]===-1,delta=sigma.slice(0,3).map(z=>lower?-z:0).concat(lower?1:0);
 for(let r0 of regions)for(let r1 of regions)for(let r2 of regions){
  let regs=[r0,r1,r2],Y=L(sigma[3],delta[3]),LL=[],ineq=[];
  for(let i=0;i<3;i++){
   let r=regs[i],y=LS(one,Y),l=[zero],u=[one],lxs=[],uxs=[],seam=LS(one,LM(y,T));ineq.push(LN(y),LS(y,one));
   if(r.label===0)uxs.push([Z,T],seam);
   if(r.label===1){lxs.push([Z,T]);uxs.push(seam)}
   if(r.label===2)lxs.push(seam);
   let c=delta[i]+1;
   for(let x of lxs){let b=LS(LM(x,tw),L(0,c));if(sigma[i]>0)l.push(b);else u.push(LN(b))}
   for(let x of uxs){let b=LS(LM(x,tw),L(0,c));if(sigma[i]>0)u.push(b);else l.push(LN(b))}
   LL.push(l);for(let a of l)for(let b of u)ineq.push(LS(a,b));
   Y=LM(LA(Y,[Z,sub(beta,r.dy)]),T);
  }
  for(let a of LL[0])for(let b of LL[1])for(let c of LL[2])ineq.push(LS(LA(LA(LA(a,b),c),v),L(0,2)));
  if(feasible(ineq)){full.add(delta.join(",")+"|"+regs.map(r=>r.label).join(","));cells++}
 }
}
if(full.size!==82||cells!==130)throw Error("net count");
```

The three shifts in a single plane span a rank-two **nondiscrete collinear** group, the same rational-versus-real-rank distinction as the linked polygon classification. The marked slice is the analogue of the old 1/8 wedge and degree-two rails; the quartic address and three-dimensional body sign remain coherent through all three gluing stages. This is an explicit upper construction for a distinct pair of regular polychora, with bracket6–82, not a statement about the existence of further Fermat primes.
