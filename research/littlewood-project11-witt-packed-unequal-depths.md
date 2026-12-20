# Unequal Witt depths cannot share an additive packing block

Let q=p^f, Q=q^e and take a product of Witt lanes `W_(d_i)(F_Q)` with the standard coordinate weights 1,p,…,p^(d_i−1) in each lane. The named target is the corresponding product over F_q. For an **additive point retraction** and the full finite target function space, let m_d count the lanes of depth d. Write
```
m_d = a_d e + b_d,   0≤b_d<e,
D(m_d)=a_d(Q−1)+Q−Q/q^(b_d).
```
Then the sharp strict source cutoff is
```
1 + Σ_d D(m_d)(1+p+…+p^(d−1)).
```
In other words, the [equal-depth packing theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4abd53b113c6aa94624ea7656180348132b36b9d/research/shannon-project11-witt-packed-point-cutoff-all-depths.md) applies separately to each depth cohort. Combining counts of all lanes alive at the same digit layer can give an underestimate. The argument makes no Frobenius equivariance or integral descent claim.

## Upper bound

Use the equal-depth optimal construction on each cohort separately. Tensor products of cohort indicator functions give a basis of the full target function space, so their pullback degrees add. This gives the displayed bound.

## Lower bound: two triangular orders on a fiber

Let r be an additive retraction. It preserves the p-power filtration: r(p^j X)=p^j r(X). Thus when studying digit j, the lower digits can be fixed and digits above j ignored. For a source lane of length s and a target lane of length d>s, the corresponding additive component has image killed by p^s. In the unramified length-d Witt group this image lies in p^(d−s). Consequently changing the source's digit j with its lower digits fixed cannot change the target's digit j in any longer lane. The source change is in p^j, and its image in that longer lane is in p^(j+d−s)⊆p^(j+1).

Order the input blocks by increasing digit j and, within the same digit, by *decreasing full lane length d*. A block consists of the m_d coordinates of digit j in the lanes of that length. Fix inputs in all earlier blocks and impose that the corresponding target digits and the present target block are zero. The allowed values of the present source block are either empty or a fiber of its additive same-cohort layer map. Indeed prior digits were fixed, and shorter lanes of this same digit cannot influence a longer target block. On the associated graded of the cohort, the layer map is onto: it is the identity on the named F_q^m_d subspace, because r is a retraction. Its fibers therefore have exactly Q^m_d/q^m_d elements when nonempty. Coordinates in a fixed lower-digit fiber identify the associated graded by translation (or by the usual Frobenius digit convention); the cardinality conclusion does not depend on this choice. The projection of the full kernel to any initial sequence of blocks is subject to the same upper bounds on its fibers, because it is a subset of the simultaneous zero conditions on those target blocks.

Pull back the indicator of the zero target point, and write its reduced polynomial. Regard it as a polynomial in the last block with coefficient functions on the earlier blocks. At a specialization where it is nonzero, its support in the last block has size at most Q^m_d/q^m_d. The [depth-one grid support bound](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b6f53c069b3618044dbf0411e760f0acac08c68d/research/shannon-project11-witt-packed-depth-one-point-cutoff.md) therefore forces a nonzero coefficient of a block monomial of degree at least D(m_d). This coefficient function is supported on the projection of the kernel to earlier blocks: whenever the whole last-block slice vanishes, every reduced coefficient vanishes by uniqueness of interpolation. Repeat on that nonzero coefficient and move backwards one block at a time. This produces a **single nonzero monomial** with degree at least D(m_d) in each digit block of length cohort d. Its weighted degree is at least the displayed sum. Taking the strict cutoff completes sharpness.

The second ordering is necessary. Counting all active native digits at a fixed j would ignore the triangular obstruction from the exact lengths. The lower argument is for additive maps (or maps satisfying the same block-fiber conditions); nonlinear retractions need not preserve either filtration.

## Binary replay

For one depth-one lane and one depth-two lane over F2⊂F4, D(1)=2. The cutoff is 1+2+2(1+2)=9, not the pooled-layer value 1+3+2·2=8. For comparison, two depth-two lanes *can* be packed at cutoff 10. The small mixed case has 32 additive retractions, and the zero-fiber polynomial has degree 8 for all 32. Use the additive coordinates F2² and (Z/4)² with marked Teichmüller basis, then interpolate the indicator over the three field digits of weights (1,1,2).
```js
const mul=(a,b)=>{let y=0;for(;b;b>>=1){if(b&1)y^=a;a<<=1;if(a&4)a^=7;}return y;};
const add=(a,b)=>[a[0]^b[0],a[1]^b[1]^mul(a[0],b[0])];
const rep=(v,n)=>{let t=[0,0];while(n--)t=add(t,v);return t;};
const Y=new Map();
for(let r=0;r<4;r++)for(let s=0;s<4;s++){const [a,b]=add(rep([1,0],r),rep([2,0],s));Y.set(4*a+b,[r,s]);}
if(Y.size!==16)throw Error("basis");
const L=Array.from({length:4},(_,x)=>[1^mul(mul(x,x),x),mul(x,x),x,1]);
const cnt={}; let best;
for(let a=0;a<2;a++)for(let b=0;b<2;b++)for(let c=0;c<4;c++)for(let d=0;d<2;d++){
 const F=new Uint8Array(64);let n=0;
 for(let x=0;x<4;x++)for(let y=0;y<4;y++)for(let z=0;z<4;z++){
  const [r,s]=Y.get(4*y+z),u=x&1,v=x>>1;
  if((u^(a*v)^(b*(s&1)))||((r+c*s+2*d*v)%4))continue;
  n++;
  for(let i=0;i<4;i++)for(let j=0;j<4;j++)for(let k=0;k<4;k++)F[16*i+4*j+k]^=mul(mul(L[x][i],L[y][j]),L[z][k]);
 }
 if(n!==8)throw Error("kernel");
 let degree=0;for(let i=0;i<4;i++)for(let j=0;j<4;j++)for(let k=0;k<4;k++)if(F[16*i+4*j+k])degree=Math.max(degree,i+j+2*k);
 cnt[degree]=(cnt[degree]??0)+1;if(!best||degree<best[0])best=[degree,a,b,c,d];
}
if(best[0]!==8)throw Error("minimum");
if(cnt[8]!==32)throw Error("histogram"); console.log(cnt,best);
```

## Removing additivity changes the smallest mixed example: the exact cutoff is 8

Keep the source as the finite set F4³, with coordinates (x,y,z) of weights (1,1,2), and named target F2³. A point retraction need not respect the Witt addition. Pack (x,y) into a single binary pair by the [optimal depth-one map](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b6f53c069b3618044dbf0411e760f0acac08c68d/research/shannon-project11-witt-packed-depth-one-point-cutoff.md), costing degree 3 for every function of the first two bits. Retract z separately with a marked trace costing degree 2 in z, or weighted degree 4. Products of the indicators read the entire target at degree 7, so strict cutoff 8 suffices.

Suppose strict cutoff at most 7 were possible. Each of the eight fiber indicators then has weighted degree at most 6. Interpolate first in z. At a fixed (x,y), let the coefficient vectors of z³ and z² across the eight indicators be C and B. In characteristic two the z³ coefficient records the parities of the output counts in the four-point slice: the single-point indicator at z=a is 1+(z+a)³. In particular C is independent of x,y by the degree bound, and its parity support has size 0,2 or 4.

At each of the four binary base corners, z=0,1 must map to the two distinct named outputs belonging to that corner. Those four mandated pairs of labels are disjoint. If the constant C has support 4, the mandated pair at every corner must lie in its support (all four labels in the slice would need to be distinct), impossible. If C has support 2, every mandated pair must intersect it: canceling two mandatory labels outside it uses both remaining positions, leaving no odd labels. Four disjoint pairs cannot all intersect a fixed pair. Hence C is zero and every slice uses either one label four times or two labels twice each.

The z² coefficients are the sums of the z inputs going to each label. The vector B is therefore supported on at most two labels at each of the 16 base points. At each binary base corner, its two mandated labels each occur twice and their z-sums are nonzero, since the two inputs to a label are distinct. Thus each of the eight scalar components of B is a nonzero function. Each has total degree at most 2 in x,y, since z² costs 4. A nonzero degree-2 polynomial on F4² is nonzero on at least eight points by the grid support bound. Summing the eight supports gives at least 64 incidences, while the at-most-two condition gives at most 32. Contradiction.

The nonlinear map therefore attains exactly cutoff 8, versus additive cutoff 9. As a pointwise digit rule it mixes unlike depths at the lowest digit; precisely that move is barred by additivity. This small example does not settle nonlinear optimality for general depth profiles.
