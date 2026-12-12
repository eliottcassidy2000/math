# Even prism matching blockers: the staggered rail phases give cubic growth
December 12, 2026. [Lagrange's odd-prism classification](lagrange_erdos151_odd_prism_all_minimal_blockers_20261212.md) revived the [old Pascal-diagonal monomer–dimer archive](fibonacci_shifted_pascal_deathstar_S61.out). On even prisms there are two perfect matchings outside that dictionary. Taking them into account changes the number of inclusion-minimal blockers from the odd-case quadratic count to **n³/2** on the even n-prism. The [old prism cycle-bank note](heraclitus_prism_cycle_bank_last_trade_and_cut_enumerator_20261211.md) uses the same marked rails for even edge sets, not the matching objects counted here.

## Classification

Let n≥4 be even. Index the rungs by cyclic positions j and the rail edges by the adjacent pair (j,j+1) and rail r∈{0,1}. Call the parity of j+r the phase of that rail edge. Choose an odd cyclic arc A of ℓ vertices, ℓ∈{1,3,…,n−1}. Forbid all (ℓ+1)/2 rungs in odd positions counted along A from its first vertex. Forbid one rail edge at each of the two boundary pairs of A. The completed minimal blockers are exactly:

1. **Two rail edges.** Both boundary edges are chosen on the same rail. Their phases differ; nothing else is forbidden.
2. **Three rail edges.** The two boundary edges are chosen on opposite rails. Their phases agree. Forbid one further rail edge of opposite phase at a pair wholly in the *interior of the complementary arc*, not at either boundary.

These descriptions never duplicate blockers. Consequently the cardinality enumerator in a variable z is

    Σ_{ℓ=1,3,…,n−1} 2n [z^((ℓ+5)/2) + (n−ℓ−1) z^((ℓ+7)/2)].

In particular n=4,6,8 give 32,108,256 minimal blockers. The matching blockers give precisely the minimal forbidden-edge sets for exactly-one-per-triangle certificates on even bipyramids. They do not price unrestricted two-colorings.

## Proof

Any matching using a rung is a monomer–dimer tiling, because fixing its rung sites leaves paths on both rails with identical, uniquely forced dimer matchings if those paths have even length. A matching without rungs chooses one of two alternating matchings on each even rail, independently. Equal choices are the two dimer-only tilings; opposite choices give two extra staggered matchings. These consist exactly of the edges of phase 0 or phase 1, respectively. Thus a full blocker must both kill the tilings and hit both phases.

As in the odd case, a forbidden rail edge makes its dimer pair unavailable. Zero forbidden dimer pairs leave an even ring tileable with no monomers; one forbidden pair leaves an even path tileable with no monomers. With at least two forbidden pairs, the cyclic dimer graph splits into paths. Even paths tile by dimers. On an odd path, the first monomer must have odd position, and any such allowed monomer tiles the path using dimers on either side. Therefore killing the tilings forces a subblocker consisting of the boundary pair prohibitions of one odd arc A plus its odd-position rung prohibitions. Choose one physical rail edge at each boundary. As the two pair indices have opposite parity, the chosen rail edges have differing phases precisely when chosen on the same rail. In that case this subblocker is already full and minimal: restoring a rung gives a tiling, and restoring a rail edge restores its staggered phase.

Otherwise the two chosen rails differ and one extra edge of the missing phase suffices, so minimality precludes any further forbidden edges. If this extra edge is at a boundary pair, one of the original edges at that pair is redundant: the pair remains cut and both phases still hit. If the extra edge cuts strictly inside A, use it and the original boundary of opposite pair-index parity. The smaller odd arc they isolate inside A starts at the same vertex parity as A; all of its odd-position rungs are forbidden. These two rail edges have opposite phases and already block, so the larger set is not minimal.

It remains to check the extra edge in the complementary arc. Restoring it restores its staggered phase. Restoring an A-rung makes A tileable, and every complementary piece is tileable since it has no forbidden rungs. If a boundary prohibition is restored, two cuts remain. Cuts of the same pair-index parity leave two even paths. For opposite-parity cuts, label A=[0,ℓ−1] and the extra pair index h∈[ℓ,n−2]. If h is even, the remaining original cut is −1; the odd arcs are [0,h] and [h+1,n−1]. The first has an allowed even-index monomer outside A, and all monomers in the second are allowed. If h is odd, the remaining original cut is ℓ−1. The odd arc [ℓ,h] has all monomers allowed; the other odd arc starts at h+1, an allowed monomer. These restorations all admit a tiling, proving minimality.

For uniqueness, a two-edge pattern determines the two cuts. Their two odd arcs have disjoint rung sets, so the forbidden rungs select just one arc. In a three-edge pattern the repeated physical-edge phase distinguishes the two original cuts; the same argument identifies the selected arc. For each ℓ there are n choices of start and two choices of the first rail. In case 2 there are n−ℓ−1 eligible extra pair positions and one choice of rail at each. Setting z=1 gives 2n Σ_{j=1}^{n/2}(1+n−2j)=n³/2.

## Exact replay

The replay generates graph matchings directly and tests all 17,043,456 forbidden sets over n=4,6,8, comparing the complete minimal-blocker families, not only their sizes.

```js
function census(n){
 const E=[];for(let j=0;j<n;j++)E.push([j,(j+1)%n],[n+j,n+(j+1)%n],[j,n+j]);
 const full=(1<<E.length)-1,M=[];
 function rec(V,b){if(!V){M.push(b);return;}const x=31-Math.clz32(V&-V);
  E.forEach(([a,c],i)=>{if(a===x||c===x){const y=a^c^x;if(V>>y&1)rec(V^(1<<x)^(1<<y),b|(1<<i));}});}
 rec((1<<(2*n))-1,0);
 const A=new Uint8Array(full+1);for(const m of M)A[full^m]=1;
 for(let i=0;i<E.length;i++){const b=1<<i;for(let j=0;j<=full;j+=2*b)for(let k=0;k<b;k++)A[j+k]|=A[j+k+b];}
 const expected=new Set(), add=m=>{if(expected.has(m))throw Error('duplicate');expected.add(m);};
 const mod=j=>(j+n)%n, rail=(j,r)=>1<<(3*mod(j)+r), rung=j=>1<<(3*mod(j)+2);
 for(let s=0;s<n;s++)for(let l=1;l<n;l+=2){
  let R=0;for(let j=0;j<l;j+=2)R|=rung(s+j);
  for(let r=0;r<2;r++){
   const left=rail(s-1,r), right=rail(s+l-1,r);
   add(R|left|right);
   const rightB=rail(s+l-1,1-r),cls=((s-1+n)&1)^r;
   for(let h=s+l;h<=s+n-2;h++)add(R|left|rightB|rail(h,1^cls^(h&1)));
  }
 }
 const sizes={};let c=0;for(let b=0;b<=full;b++){
  if(A[b])continue;let minimal=true;for(let q=b;q;q&=q-1)if(!A[b^(q&-q)]){minimal=false;break;}
  if(minimal){if(!expected.delete(b))throw Error(JSON.stringify({n,b}));const k=b.toString(2).replace(/0/g,"").length;sizes[k]=(sizes[k]??0)+1;c++;}
 }
 if(expected.size||c!==n*n*n/2)throw Error('missing');
 return {n,matchings:M.length,c,sizes,checked:full+1};
}
for(const n of [4,6,8])console.log(census(n));
```
