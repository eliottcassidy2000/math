# Exact seventeen-shore revival: unique clock 273

The [odd-shore rigidity](https://github.com/eliottcassidy2000/math/blob/428093b959aa71aa1a85056338f54a7caba5967e/research/gilbreath-crown-five-shore-frobenius-moment-obstruction.md) and [quotient sieve](https://github.com/eliottcassidy2000/math/blob/2e0476e30e2ea6b5789231caa4546066175e3b8d/research/gilbreath-odd-shore-crown-classification-11-13-15.md) lead to the exact next classification: **an odd-abelian exact-sixteen translation crown with a seventeen-element shore exists uniquely on C273**, up to translation and automorphism. Its A is the cyclic Singer difference set below.

## A general projection test

For a candidate finite odd abelian G, let p divide N=|G|, r be the rank of its p-primary elementary quotient, f=ord_p(2), and g=N/p. Choose a nonzero linear functional on this quotient. Every A orbit of length d either projects to d copies of zero, or (only when f|d) to one nonzero f-cycle repeated d/f times. Let n be the number of A orbits of such divisible lengths. Their representatives generate the quotient, so n≥r. Choose r−1 independent representatives to lie in the kernel of the functional. Some nonzero functional therefore has support on at most n−r+1 of those n orbits. Enumerate all such supports and assign their f-cycles on C_p. This is an overapproximation, hence a sound exclusion criterion.

Write P for the resulting projected A count vector. The complementary fiber Y must be a doubling-invariant integer vector with P≤Y≤g and P^-Y=gJ+16[0]. Solve on the orbit representatives under doubling, modulo the prime1000003>g. A nonsingular result is unique; reject unless every coordinate lifts into [P_i,g] and the full integer system holds. A singular reduction is conservatively allowed.

The group-orbit sieve from the previous note produces exactly 36 candidates for a=17. The projection test rejects 32, leaving four rows:
- G=C3×C7×C13, N=273, orbit partition 2+3+12, |C|=17.
- G=C9×C9×C3×C7, N=1701, orbit partition 2+3+6+6, |C|=101.
- G=C9×C5×C5×C13, N=2925, orbit partition 1+4+12, |C|=173.
- G=C3×C3×C5×C5×C13, N=2925, orbit partition 1+4+12, |C|=173.
Excluded rows (all possible projections in at least one prescribed low-support quotient fail):
- G=C3×C5×C5×C5, orbit partition 1+4+4+4+4: p=3, r=1, support bound 4, 15 tested assignments.
- G=C5×C5×C7×C7, orbit partition 3+3+3+4+4: p=5, r=2, support bound 1, 2 tested assignments.
- G=C3×C3×C5×C31, orbit partition 2+2+2+2+4+5: p=5, r=1, support bound 1, 1 tested assignments.
- G=C3×C3×C5×C31, orbit partition 2+2+4+4+5: p=5, r=1, support bound 2, 3 tested assignments.
- G=C9×C5×C31, orbit partition 2+4+5+6: p=5, r=1, support bound 1, 1 tested assignments.
- G=C3×C3×C5×C31, orbit partition 4+4+4+5: p=3, r=2, support bound 2, 6 tested assignments.
- G=C9×C5×C31, orbit partition 5+12: p=31, r=1, support bound 1, 6 tested assignments.
- G=C3×C3×C5×C31, orbit partition 1+2+4+5+5: p=3, r=2, support bound 1, 2 tested assignments.
- G=C3×C3×C5×C31, orbit partition 1+2+4+10: p=5, r=1, support bound 1, 1 tested assignments.
- G=C3×C3×C3×C3×C3×C7, orbit partition 2+2+2+2+2+2+2+3: p=7, r=1, support bound 1, 2 tested assignments.
- G=C9×C3×C3×C3×C7, orbit partition 2+2+2+2+3+6: p=7, r=1, support bound 2, 8 tested assignments.
- G=C3×C3×C3×C3×C3×C7, orbit partition 2+2+2+2+3+6: p=7, r=1, support bound 2, 8 tested assignments.
- G=C3×C3×C3×C3×C3×C7, orbit partition 1+2+2+2+2+2+3+3: p=3, r=5, support bound 1, 5 tested assignments.
- G=C3×C3×C3×C3×C3×C7, orbit partition 1+2+2+2+2+2+6: p=7, r=1, support bound 1, 2 tested assignments.
- G=C9×C3×C3×C3×C7, orbit partition 1+2+2+2+2+2+6: p=7, r=1, support bound 1, 2 tested assignments.
- G=C9×C3×C3×C3×C7, orbit partition 1+2+2+6+6: p=7, r=1, support bound 2, 8 tested assignments.
- G=C9×C9×C3×C7, orbit partition 1+2+2+6+6: p=7, r=1, support bound 2, 8 tested assignments.
- G=C3×C5×C127, orbit partition 2+4+4+7: p=5, r=1, support bound 2, 3 tested assignments.
- G=C3×C7×C7×C31, orbit partition 3+3+5+6: p=7, r=2, support bound 2, 18 tested assignments.
- G=C3×C7×C7×C31, orbit partition 5+6+6: p=7, r=2, support bound 1, 4 tested assignments.
- G=C3×C7×C7×C31, orbit partition 1+2+3+3+3+5: p=3, r=1, support bound 1, 1 tested assignments.
- G=C3×C7×C7×C31, orbit partition 1+2+3+5+6: p=7, r=2, support bound 1, 4 tested assignments.
- G=C3×C7×C7×C31, orbit partition 1+3+3+10: p=7, r=2, support bound 1, 4 tested assignments.
- G=C3×C5×C5×C73, orbit partition 4+4+9: p=3, r=1, support bound 2, 3 tested assignments.
- G=C7×C7×C127, orbit partition 1+3+3+3+7: p=7, r=2, support bound 2, 18 tested assignments.
- G=C3×C5×C7×C7×C13, orbit partition 2+3+12: p=7, r=2, support bound 1, 4 tested assignments.
- G=C5×C7×C11×C31, orbit partition 3+4+10: p=5, r=1, support bound 1, 1 tested assignments.
- G=C3×C31×C151, orbit partition 2+15: p=3, r=1, support bound 1, 1 tested assignments.
- G=C3×C3×C3×C3×C3×C3×C5×C5, orbit partition 1+2+2+2+2+4+4: p=3, r=6, support bound 1, 6 tested assignments.
- G=C3×C3×C5×C5×C7×C31, orbit partition 1+3+4+4+5: p=3, r=2, support bound 1, 2 tested assignments.
- G=C9×C3×C3×C3×C5×C7×C7, orbit partition 2+2+3+4+6: p=5, r=1, support bound 1, 1 tested assignments.
- G=C9×C9×C3×C5×C7×C7, orbit partition 1+4+6+6: p=5, r=1, support bound 1, 1 tested assignments.

## Three residual exclusions

At N1701, G=C9²×C3×C7, A orbit partition 2+3+6+6. The two six-cycles must generate both order-nine factors. Together with the order-three representative they form a generating tuple for the whole 3-primary group, with matching product of orders, hence an isomorphism from C9²×C3. Choose a projection to C9 isolating one six-cycle faithfully. Projected A consists of eleven zeros and the six units of C9. At a primitive ninth root of unity their sum is zero, hence α=11; the complementary Fourier value 16/11 is nonintegral. Impossible.

At N2925 (both candidate 3-primary types), the four-cycle and twelve-cycle representatives must project to independent nonzero vectors in the elementary C5² factor, because only they can generate it. Take a C5 projection isolating the four-cycle. Projected A is thirteen zeros plus the four nonzero residues; α=12 at any nontrivial character. Complementary value16/12 is not integral. This shows why the first existential projection test is not enough: the *same* marked vector space provides both dual coordinate functions.

## Surviving 273 construction and uniqueness

G=C3×C7×C13=C273. C has size17 and contains A, so C=A and we need A^-A=J+16[0]. The partition is 2+3+12. There is one 2-cycle on the order-three subgroup, two 3-cycles on the order-seven subgroup, and a finite list of 12-cycles. Check all possible 12-cycles and both 3-cycles using the code below. There are exactly twelve solutions, each with a primitive 12-cycle representative (a unit modulo273). They make a single orbit under multiplication by units; one choice is
    A={91,182,117,234,195,1,2,4,8,16,32,64,128,256,239,205,137}.
Every nonzero residue occurs once as an ordered difference. This gives the projective-plane order16 Singer difference set and a rank-optimal 273-port translation crown. No claim that all possible projective planes come from this mechanism.

```js
const N=273;
function orb(x){let z=[],y=x;do{z.push(y);y=2*y%N}while(y!==x);return z}
let seen=new Set,sol=[];
for(let i=1;i<N;i++)if(!seen.has(i)){
 const o=orb(i);o.forEach(x=>seen.add(x));if(o.length!==12)continue;
 for(let t of [39,117]){
  let A=[91,182,...orb(t),...o];if(new Set(A).size!==17)continue;
  let D=Array(N).fill(0);for(let x of A)for(let y of A)D[(y-x+N)%N]++;
  if(D[0]===17&&D.slice(1).every(x=>x===1))sol.push({A,rep:i,t});
 }
}
console.log(sol.length,sol[0]);
```

Replay the projection test with candidate list from sieve(17) in the prior note:
```js
function inv(a,p){let t=0,u=1,b=p;while(a){let q=Math.floor(b/a);[b,a]=[a,b%a];[t,u]=[u,t-q*u]}return ((t%p)+p)%p}
function prep(p){let orb=[[0]],idx=new Int32Array(p);idx.fill(-1);idx[0]=0;for(let i=1;i<p;i++)if(idx[i]<0){let a=[],x=i;do{a.push(x);idx[x]=orb.length;x=2*x%p}while(x!==i);orb.push(a)}return {orb,idx,f:orb[1].length}}
function check(p,g,counts,P){
 let {orb,idx}=P,n=orb.length,H=orb.map((o,i)=>{let R=new Array(n+1).fill(0);for(let j=0;j<n;j++)for(let x of orb[j])R[idx[(o[0]+x)%p]]+=counts[j];R[n]=g+(i===0?16:0);return R});
 let orig=H.map(x=>x.slice()),m=1000003;
 for(let k=0;k<n;k++){let i=k;while(i<n&&!H[i][k])i++;if(i===n)return true;[H[i],H[k]]=[H[k],H[i]];let R=H[k],u=inv(R[k],m);for(let j=k;j<=n;j++)R[j]=R[j]*u%m;for(let i=0;i<n;i++)if(i!==k&&H[i][k]){let r=H[i],q=r[k];for(let j=k;j<=n;j++)r[j]=((r[j]-q*R[j])%m+m)%m}}
 let v=H.map(r=>r[n]);return v.every((x,i)=>x<=g&&x>=counts[i])&&orig.every(row=>row.slice(0,n).reduce((s,x,i)=>s+x*v[i],0)===row[n]);
}
function proj(row,p,r){let P=prep(p),{orb,f}=P,ds=row.part.filter(d=>d%f===0&&d>1),lim=ds.length-r+1,g=row.N/p;if(lim<1)return false;let cnt=new Array(orb.length).fill(0);cnt[0]=17;
 function dfs(i,k){if(i===ds.length)return k>0&&check(p,g,cnt,P);if(dfs(i+1,k))return true;if(k===lim)return false;let d=ds[i];cnt[0]-=d;for(let j=1;j<cnt.length;j++){cnt[j]+=d/f;let ok=dfs(i+1,k+1);cnt[j]-=d/f;if(ok){cnt[0]+=d;return true}}cnt[0]+=d;return false}
 return dfs(0,0);
}
console.log(sieve(17).filter(row=>Object.keys(factor(row.N)).map(Number).every(p=>proj(row,p,row.type.filter(t=>t%p===0).length))));
```

The next general improvement is to carry the whole elementary dual: evaluating the orbit generators on all linear functionals yields an r-dimensional linear subspace of coefficient vectors, every one of whose nonzero vectors must pass projected integral readout. One existential low-support test is weaker than this; the 2925 exclusions use exactly that distinction. The four surviving odd shore sizes through17 are now 3,5,9,17, with group orders7,21,73,273. The forbidden sizes in between are completely excluded in this model.
