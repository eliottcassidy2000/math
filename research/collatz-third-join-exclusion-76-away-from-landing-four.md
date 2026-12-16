# The 76-inverse layer is closed away from landing 4

For the fixed genuine **(32,32)** pair, [all landings of the initial repeated 110 ascent are excluded through 75 inverses](https://github.com/eliottcassidy2000/math/blob/e46ac398dd758ac111d1d4447259359d557f269b/research/heraclitus_collatz_third_join_exclusion_75_shared_branch_bank.md). At reverse length **76**, landing 5 and all later landings on that ascent are now excluded, for every rung k≥7. Only landing 4 remains at this length in this replay. There is no restriction to seeds with a marked table seam.

| Landing | Height and marked ternary passes | Dyadic passes | One shared pair of base residue classes through prime 127 | Coefficient and ordinary prime checks | Mod-3⁵ check survivors |
|---:|---:|---:|---:|---:|---:|
| 5 | 27,874 | 3,254 | 70 | 22 | 0 |
| 7 | 7,761 | 53 | 2 | 0 | 0 |
| 8 | 24 | 1 | 0 | 0 | 0 |
| 10 | 5,005 | 45 | 0 | 0 | 0 |
| 11 | 1 | 0 | 0 | 0 | 0 |
| 13 | 22 | 0 | 0 | 0 | 0 |
| 16 | 61 | 0 | 0 | 0 | 0 |

All other later landings have zero height-and-ternary passes. At lengths ≤75 use the whole-ascent certificate linked above. Neither proof removes the original two joins.

## Later blocks extended through 86

The same scan at every length from 77 through 86 rejects all landings in blocks q≥2. It neither skips nor imposes a seam on any Pell seed. Together with the separate [first-block landing-5 result through 86](https://github.com/eliottcassidy2000/math/blob/c555a67a59a2ec3f92e32823201b5240490b5cb8/research/collatz-landing-five-excluded-through-86.md), this leaves only landing 4 to search above the [whole-ascent cutoff of 76](https://github.com/eliottcassidy2000/math/blob/86553921ae808b6d967b3a6fddb5e32202c92131/research/collatz-third-fresh-square-join-exclusion-76-whole-ascent.md), through length 86.

| Reverse length | Height + ternary | Dyadic | Shared through 127 | Ordinary checks | Mod-3⁵ | After full linked checks |
|---:|---:|---:|---:|---:|---:|---:|
| 77 | 14,373 | 104 | 1 | 0 | 0 | 0 |
| 78 | 108,124 | 1,363 | 14 | 1 | 0 | 0 |
| 79 | 125,579 | 1,533 | 40 | 8 | 0 | 0 |
| 80 | 143,241 | 1,645 | 23 | 2 | 0 | 0 |
| 81 | 953,647 | 15,831 | 192 | 49 | 0 | 0 |
| 82 | 1,129,171 | 18,481 | 369 | 37 | 0 | 0 |
| 83 | 4,924,167 | 96,551 | 1,309 | 129 | 0 | 0 |
| 84 | 8,056,966 | 167,692 | 3,583 | 199 | 1 | 0 |
| 85 | 9,606,660 | 193,407 | 3,979 | 458 | 1 | 0 |
| 86 | 52,704,031 | 1,291,206 | 26,309 | 5,762 | 16 | 0 |

For these later blocks, rerun the later-block generator at each indicated L, then run the same three filters and append the phase engine from the [65-step certificate](https://github.com/eliottcassidy2000/math/blob/b5dfbe1e93754fa23791bde9b5051b7cd79b505b/research/collatz-third-square-join-exclusion-65-marked-prefix.md) through `exactVeto`. Only the rows marked in the last nonempty column need `exactVeto(t,10002)`; all 18 fail. The height comparison is unchanged through 86: terms below the leading slope are uniformly bounded by 2^2000 under the geometric landing cutoff, far below the known seed lower bound. Exact slope equality is handled directly.

## What transfers

The [Gilbreath shared input](https://github.com/eliottcassidy2000/math/blob/77bd18b5a62c1e2f430ad6db2742d9a893c99d5c/research/gilbreath-shared-phase-single-patch-finite-wedge-999983.md) and the [named same-subset Hall cut](https://github.com/eliottcassidy2000/math/blob/2038f12b741089d1d99fb7093b17084d215623d8/research/erdos600-omitted-cross-all-capacities-compressed-hall.md) suggest an economical early gate. Keep one of the four marked integrality exponent classes and one of the four marked dyadic exponent classes. Only eight pairs agree in parity. For each ordinary prime, compute a mask of the pairs on which its square test could succeed. Intersect the masks across all primes before discarding the pair labels. This is a *necessary* test: it does not require agreement of all remaining digits, and surviving masks need not correspond to an actual seed. Here it cuts 3,353 dyadic candidates to 72; the older individual/ternary filters reject those 72. No new expensive Pell-prime search is needed for these landings.

## Exhaustiveness and replay

For landing 5 use the C++ block from the [landing-five certificate](https://github.com/eliottcassidy2000/math/blob/07c9ac9f81b5b542b9e728e24c6289fb12d9e1ed/research/fermat-collatz-first-block-landing-five-through-75-and-7-31-landing-four.md) with argument 76. The bounds on its signed 128-bit products still hold at j=5 and L=76: the largest summed exponents in its height products are below 126. All earlier dyadic counts reproduce. Keep length 76 only. For q≥2 use the independent arbitrary-precision scan below. At length 75 that scan gives the known 7,562 height passes and 53 dyadic passes for q≥2.

For the later scan, a landing j=3q+r has A=3^(2q+r), D=2^j and d=7 or 10. The finite bound is 9^q·2^L<2·8^q·3^L. As in the [whole-ascent layer 69 proof](https://github.com/eliottcassidy2000/math/blob/fac9dd3cedb92a8b33d7832809c85f8493f7000c/research/collatz-third-fresh-square-join-exclusion-69.md), for this pair the seed is so large that the sign of the height comparison is forced by the slope, whenever the slopes differ. Equality at L=76 would need j=76 by the 2-adic valuation, which actually **can occur** (q=25,r=1). Even in that case it would also require h=2q+r=51. To cover equality, the scan below includes that possible odd count and tests the remaining constant exactly. This does not change the displayed ledger. The minimum reachable odd count bound is tested after every prefix. After an odd inverse we read the ternary residue; an even inverse inherits the earlier constraint. All dyadic rungs before the test stabilizes are retained.

Use the arithmetic portion of the [61-step engine](https://github.com/eliottcassidy2000/abstract-structures/blob/78783b0492138447b9696b81106d292f45a2fc85/concepts/guarded-computation/collatz-third-square-join-61-common-pell-phases.md), deleting its enumeration and driver, followed by the shared-gate block. Feed each emitted row through `commonPrefix(t)`, `check(t)`, then `test3(t,3000)`; each row is rejected. A running implementation can stop at those gates.

### Later-block generator (Node)

```js
const L=+process.argv[2],p2=Array.from({length:1200},(_,i)=>2n**BigInt(i)),p3=Array.from({length:800},(_,i)=>3n**BigInt(i)),B=30838685117n;
const m=(x,n)=>(x%n+n)%n;
for(let q=2;p3[2*q]*p2[L]<2n*p2[3*q]*p3[L];q++)for(let r=1;r<=2;r++){
 const j=3*q+r,g=2*q+r,d=BigInt(r===1?7:10),D=p2[j],A=p3[g],N=Math.min(L,g+22),Q=p3[N],k0=Math.max(7,q+1);
 const needed=p3.findIndex(x=>D*x>A*p2[L]);if(needed>L)continue;
 let z=m(-A*B,Q);for(let i=0;i<j;i++)z=(z+(z%2n?Q:0n))/2n;
 const target=Array.from({length:L+1},(_,l)=>Array.from({length:l+1},(_,h)=>(z*p2[l])%p3[Math.min(h,g+22)]));
 const W=[];
 let counts=[0,0];
 function dfs(l,h,c){
  if(h+L-l<needed)return;
  if(l<L){
   W[l]=0;dfs(l+1,h,2n*c);
   const x=2n*c-p3[h];if(h>=g+22||m(x,p3[h+1])===target[l+1][h+1]){W[l]=1;dfs(l+1,h+1,x);}return;
  }
  if(h<needed||(D*p3[h]===A*p2[L]&&c>=-5n*p3[h]))return;counts[0]++;
  const H=p3[h],co=c-d*H,ca=A*(p2[l]+H);
  let a=co,v=0;for(;a%2n===0n;a/=2n)v++;
  const loc=(n,N)=>{if(!n)return true;let v=0;for(;n%2n===0n;n/=2n)v++;return !(v&1)&&n*H%p2[Math.min(3,N-v)]===1n;};
  for(let k=k0;k<=Math.max(k0,Math.floor((v+j+5)/3));k++){const t=3*k-j,N=t+3;if(!loc(m(ca*p2[t]+co,p2[N]),N))continue;
    counts[1]++;console.log(JSON.stringify([j,l,h,String(c),W.join(''),k0,String(ca),String(co)]));break;
  }
 }
 W[0]=0;dfs(1,0,-2n*d);if(counts[0])console.error(j,counts);
}
```

### Shared base-residue gate

```js
const pf=primes.filter(p=>p!==3&&p<=127).map(p=>{
 const P=BigInt(p),d0=p-1,sq=new Uint8Array(p);for(let x=0;x<p;x++)sq[x*x%p]=1;
 let u=1,v=1,d=0,vs=[];do{vs.push(v*v%p);[u,v]=[(5*u+12*v)%p,(2*u+5*v)%p];d++;}while(u!==1||v!==1);
 const g1=gd(d,Number(n0)),g2=gd(d,Ms),phaseMasks=new Map;for(let e=0;e<d;e++){
  let z=0;for(let a=0;a<E.length;a++)for(let b=0;b<ES.length;b++)if(Number(E[a]%2n)===ES[b]%2&&Number(E[a]%BigInt(g1))===e%g1&&ES[b]%g2===e%g2)z|=1<<(a*4+b);
  phaseMasks.set(vs[e],(phaseMasks.get(vs[e])??0)|z);
 }
 return [p,P,sq,[...phaseMasks].filter(x=>x[1])];
});
const preCache=new Map;
function commonPrefix(w){
 const [j,l,h,, , ,cas,cos]=w,key=[j,l,h].join(',');let T=preCache.get(key);
 if(!T){
  const ca=BigInt(cas),H=3n**BigInt(h),D=2n**BigInt(j),F=H*D*P,U=8n*J*ca, V=ca*K;
  T=pf.map(([p,q,sq,ph])=>{
   const a=Number(mod(U*F,q)),b=Number(mod(V*F,q)),c=Number(mod(D*P*F,q));let masks=new Uint16Array(p),zeros=0,sum=0;
   for(let i=0;i<p;i++){let z=0;for(const [x,c0] of ph)if(sq[(a*x+b+c*i)%p])z|=c0;masks[i]=z;if(!z)zeros++;for(let bit=0;bit<16;bit++)sum+=(z>>bit)&1;}
   return {q,masks,score:sum/p,zeros};
  }).sort((x,y)=>x.score-y.score);
  preCache.set(key,T);
 }
 let z=65535,co=BigInt(cos);for(const {q,masks} of T){z&=masks[Number(mod(co,q))];if(!z)return false;}return true;
}
```
