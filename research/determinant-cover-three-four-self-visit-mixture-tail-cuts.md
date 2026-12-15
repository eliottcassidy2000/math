# Three cuts solve the mixed 3-self / 4-self line regime

Extend the [fixed even family calculation](https://github.com/eliottcassidy2000/math/blob/f3720f33fcd5bbcfbc0d4e2f037c812acfcb2918/research/ramanujan_det_cover_fixed_balanced_family_interior_cuts.md). Prescribe l lines of profile (3,3,6) and n lines of profile (4,4,4), in X-self, Y-self, mixed order, and arbitrary family stocks of the correct sizes. The three sheet totals have an **exact test using three cuts and two parities**, after splitting each total between the two line profiles. In particular l=h,n=0 solves the entire fixed (3,3,6) regime. Other lines of the [general mask theorem](https://github.com/eliottcassidy2000/math/blob/6c569d480e32ede605b5a9c7299aa427931da771/research/determinant-cover-positive-packing-with-self-node-visits.md) may have different capacities; they are not covered here.

## Statement

Translate the largest stock label of each family to zero separately in F₂². Let a_X and a_Y be the two self-family translations, and let σ=a_X⊕a_Y. Set h=l+n. After translation, an old word w on a (3,3,6) line becomes the word obtained by flipping sheet i>0 when bit i of σ is 1, leaving sheet 0 unchanged. On a (4,4,4) line no sheet flips from the translation. This is because only the two families with odd length contribute a translation to the relative XOR.

Write t_i for the original positive totals. Try an integer split p_i in [max(0,t_i−n), min(l,t_i)] for each sheet. Let u_i equal p_i or l−p_i according as the odd profile does not or does flip sheet i; let v_i=t_i−p_i. Let B_ij be the total translated stock over all families whose relative label separates sheets i,j. The exact test is that some split satisfies
```
D_ij = |u_i−u_j| + |v_i−v_j| ≤ B_ij,
D_ij ≡ B_ij mod 2,                  for all three pairs i,j.
```
The third parity follows from the first two. This searches only the three cohort totals, not the line words or stock allocations.

## Proof

For a chosen split, every actual allocation has at least D_ij disagreements between sheets i,j. Its disagreement parity is the parity of the two positive totals, hence equals D_ij modulo two. Every disagreement requires at least one separating stock label on that line; taking XOR over lines gives the stock parity condition. This proves necessity.

Conversely choose nested positive tails separately in the two cohorts; these attain the minima D_ij all at once without changing normalized totals. In general let N_g count how often this prescribed normalized word list requests the nonzero relative label g, and C_g be the corresponding aggregate translated stock. The three cuts are precisely N_g+N_j≤C_g+C_j for the three distinct pairs g,j of nonzero labels. Start with singleton reservations. At most one label can be deficient, and if g is deficient by d then both other labels have at least d surplus. Replace d singleton g reservations by the complementary pair. The unused nonzero counts all have the same parity because the total relative XOR matches. If they are odd, flip any nonzero reservation between its singleton and complementary pair (the labels to add have odd unused stock and hence at least one available). If all requests are zero, place all three labels on one row instead. This makes the unused counts even. The empty height is immediate.

Restore family names one nonzero label at a time by the [paired transfer construction](https://github.com/eliottcassidy2000/math/blob/f3720f33fcd5bbcfbc0d4e2f037c812acfcb2918/research/ramanujan_det_cover_fixed_balanced_family_interior_cuts.md). Assign the reserved rows to families within stock, then repair wrong family parities in pairs, either moving one reservation between the selected families at its row or inserting one copy into each of the two families when both have no reservations. Unrepaired family row sets for that label remain disjoint, so the procedure uses at most one of each nonzero label in a family row cell. It preserves aggregate parity at every row.

Finally give a family row one zero if the count so far has the wrong parity for its own row length. A self family reserves at most two nonzero labels (one of the three original labels was translated to zero), so at most three visits have been used there. The mixed family uses at most four. All target family row lengths therefore suffice. Each zero stock is at least h: each self stock has at least 3h visits in three possible labels, and the mixed stock has at least 4h in four. Thus all zero reservations fit. Every remaining family-row capacity and family-label stock is even, so distribute identical pairs independently in each family. Undoing the translations recovers the requested sheet totals and actual labels. These are positive sums of transported test classes, not effective curves on the pinned surface.

## Direct checks

The fixed (3,3,6) test agreed with direct row enumeration for 17,500 requests of height one and two. The replay below checks 16,200 two-row requests with one line of each profile, without using the nested-tail argument in the direct enumerator.

```js
const sum=a=>a.reduce((x,y)=>x+y,0);
function cut(S,l,n,t){
 const H=l+n,C=[0,0,0,0];let M=0;
 S.forEach((v,f)=>{let g=v.indexOf(Math.max(...v)); if(f<2)M^=g;v.forEach((u,i)=>C[i^g]+=u);});
 const B=[C[1]+C[3],C[2]+C[3],C[1]+C[2]];
 const lo=t.map(a=>Math.max(0,a-n)),hi=t.map(a=>Math.min(l,a));
 for(let i=lo[0];i<=hi[0];i++)for(let j=lo[1];j<=hi[1];j++)for(let k=lo[2];k<=hi[2];k++){
  const p=[i,j,k], u=p.map((a,f)=>f&&((M>>(f-1))&1)?l-a:a),v=t.map((a,f)=>a-p[f]);
  if([[0,1],[0,2],[1,2]].every(([a,b],f)=>{
   const d=Math.abs(u[a]-u[b])+Math.abs(v[a]-v[b]);return d<=B[f]&&((d^B[f])&1)===0;
  }))return true;
 }return false;
}
function bruteTwo(S){
 function sub(P,c,i=0,r=[]){if(i===3)return c<=P[i]?[r.concat(c)]:[];let a=[];for(let j=0;j<=Math.min(c,P[i]);j++)a.push(...sub(P,c-j,i+1,r.concat(j)));return a;}
 const X=sub(S[0],3),Y=sub(S[1],3),M=sub(S[2],6),R=new Set;
 const xor=A=>A.reduce((z,P)=>P.reduce((w,m,i)=>w^(m&1?i:0),z),0);
 const allxor=xor(S),word=(r,w)=>[w,w^(r&1),w^(r>>1)];
 for(const x of X)for(const y of Y)for(const m of M){const z=xor([x,y,m]);for(let u=0;u<2;u++)for(let v=0;v<2;v++){
 const a=word(z,u),b=word(z^allxor,v);R.add(a.map((n,i)=>n+b[i]).join());}}
 return R;
}
let state=7833;function rng(n){state=(Math.imul(state,1664525)+1013904223)>>>0;return (state>>>13)%n;}
let count=0;
for(let q=0;q<600;q++){const S=[7,7,10].map((l,f)=>{const a=[0,0,0,0];for(let i=0;i<l;i++)a[rng(f<2?3:4)+(f<2?1:0)]++;return a;});const z=bruteTwo(S);for(let a=0;a<3;a++)for(let b=0;b<3;b++)for(let c=0;c<3;c++){const t=[a,b,c];if(cut(S,1,1,t)!==z.has(t.join()))throw Error(JSON.stringify({S,t}));count++;}}
if(count!==16200)throw Error(count);
```
