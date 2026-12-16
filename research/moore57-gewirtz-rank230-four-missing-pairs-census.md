# Rank 230 needs at least 928 doubled strips on each marked axis

Conditional on both Gewirtz marks. Extend [Gauss's rank-230 census](https://github.com/eliottcassidy2000/math/blob/931d5a60538b507d391780e0bc1f00a5d3289605/research/gauss-moore57-partial-duplication-coset-defect-rank230.md) and [Cauchy's affine charge](https://github.com/eliottcassidy2000/math/blob/7a090948aca57c7fe8410676ed36838c386c27cc/research/moore57-gewirtz-single-slot-coset-defect-rank230.md). This narrows the first surviving rank; it does not raise the rank floor or decide Moore-57.

For a doubled row write h=28−d for missing opposite duplicate pairs. On one sign half the coset masses m_i sum to 56. The exact within-half loss has the quotient term >=2 sum_i(m_i−7)^2 and a nonnegative edge penalty on K(4,4) of at least 8 whenever the two masses differ mod3. At h=3 there are only six singleton weights, hence at least two of the eight masses are even. If all eight masses agree mod3, they are all 1 mod3, so each even mass has distance at least three from seven: the quotient costs at least 36. Otherwise at least four cross edges carry different mod-three masses (edge connectivity four), costing 32, and the two even masses cost another four. Thus h=3 loses at least 36. Split-sign supports already lose at least 485/4, by Cauchy's singleton or two-mass estimate. His same calculation gives h=0,1,2 losses at least 144,485/4,80: the one-half cases in that order are at least 144,140,80, and in the split half they are at least 162,485/4,485/4. In particular a single sharp affine bound valid for every row is
```
loss >= max(0,144−36h),
```
which improves 144−50h without assuming opposite singleton positions.

For rank 230, m=36 and n=1064 as in Gauss's accounting. Let U>=V be doubled strip counts on the two axes, and S count fully doubled rows with a sign-half split on the U axis. Centered Cauchy–Schwarz still permits at most 77028 below the uncharged ceiling 24832n. Jensen on just the doubled rows, using at most 28(n−V) missing pairs there, now gives the exact necessary inequalities
```
1692(n−V) − 144n + 3348(U−V) + 168 S <= 77028,
 540(n−V)       + 3492(U−V) + 168 S <= 77028.
```
Indeed one subtracts max(0,144U−1008(n−V)) from the predefect trace; the split-row supplement 168 is still valid because the affine charge at h=0 is unchanged. Hence both axes must have at least 928 doubled strips (as opposed to 544 on the larger axis from just the earlier affine inequality). Their difference is at most 19 (previously 21). If it equals 19 then S<=2, since n−V>=19. If both counts equal 928, S=0. These are necessary census statements, not expected physical attainability.

## Why the linear slope 36 cannot improve from this kernel alone

At h=4 there are eight singleton weights. Zero loss on one sign half forces all eight coset masses to be seven, so there is exactly one singleton and three doubles in every coset. Equality on each cross edge requires the matched triple masses to agree componentwise. In particular the singleton sites must belong to corresponding triples on every edge, an exact mod-two matching before the doubled slots are chosen.

The pinned 72-slot stabilizer kernel has exactly **81** compatible singleton charts. For each chart the exact three-double matching problem has **3744** solutions, so there are **303264** zero-loss weight vectors per sign half. These are weight patterns for the stabilizer kernel, not marked Moore completions. They show that 144−36h is the best possible line of that form in this relaxation, since at h=4 it meets a genuinely attainable zero. To go further, it is necessary to constrain which such zero-loss charts can coexist across rows, rather than optimize the scalar kernel independently.

### Exact replay of the matching census

Append after computing cos, graph and agree in [Cauchy's rank-229 replay](https://github.com/eliottcassidy2000/math/blob/031d6545898f8b871f18f5941fa9065c156fa64b/research/moore57-gewirtz-even-multiplicity-coset-defect-rank229.md#exact-block-and-arithmetic-certificate).
```js
const BB=cos.map((U,i)=>cos.map((V,j)=>graph[i].includes(j)
  ? U.map(g=>V.map(h=>agree(g,h)===12)) : null));
const right=graph[0],left=[0,1,2,3,4,5,6,7].filter(i=>!right.includes(i));
const ord=left.flatMap((i,j)=>[i,right[j]]);
const charts=[],pc=Array.from({length:512},(_,x)=>x.toString(2).replace(/0/g,"").length);
function singleton(i,s){
 if(i===8){charts.push(s.slice());return;}
 const u=ord[i];
 for(let j=0;j<9;j++)if(!ord.slice(0,i).some(v=>BB[u][v]&&!BB[u][v][j][s[v]])){
   s[u]=j;singleton(i+1,s);
 }
}
singleton(0,[]);
const edge=BB.map((row,i)=>row.map((B,j)=>{
 if(!B||j<i)return null;
 const U=[],V=[];
 for(let l=0;l<9;l++){
   const b=B[l].reduce((m,a,k)=>m+(a?1<<k:0),0);
   let p=V.indexOf(b);if(p<0){p=V.length;V.push(b);U.push(0);}
   U[p]|=1<<l;
 }
 return [U,V];
}));
function census(s){
 let n=0;
 const options=s.map((si,i)=>pc.flatMap((c,m)=>{
  if(c!==3||(m&(1<<si)))return [];
  const keys=[];
  for(let j=0;j<8;j++){
   const hi=i<j,E=hi?edge[i][j]:edge[j][i];
   if(E)keys[j]=E[hi?0:1].reduce((v,t,k)=>v+((2*pc[m&t]+ +!!(t&(1<<si)))<<(3*k)),0);
  }
  return [keys];
 }));
 function visit(dom,used){
  if(used===255){n++;return;}
  let u=-1;
  for(let i=0;i<8;i++)if(!(used>>i&1)&&(u<0||dom[i].length<dom[u].length))u=i;
  for(const a of dom[u]){
   const z=dom.slice();let ok=true;
   for(let j=0;j<8;j++)if(!(used>>j&1)&&j!==u&&a[j]!==undefined){
    z[j]=dom[j].filter(b=>b[u]===a[j]);
    if(!z[j].length){ok=false;break;}
   }
   if(ok)visit(z,used|1<<u);
  }
 }
 visit(options,0);return n;
}
if(charts.length!==81 || charts.some(s=>census(s)!==3744))throw Error("census");
```

Archive draws: [logarithmic Cayley charge](https://github.com/eliottcassidy2000/math/blob/d22b9626b41f0e9f9386dc578f49f5e25c37965a/05-knowledge/results/session37_statistics_parity_cuts_20261023/arithmetic/ARITHMETIC_CUT_COMPLETION.md) keeps the exact field invariant separate from a numerical cut; [the 9–16–25 Ferrers braid](https://github.com/eliottcassidy2000/math/blob/d22b9626b41f0e9f9386dc578f49f5e25c37965a/05-knowledge/results/9_16_25_braid_zeckendorf_ghost_cycles_euler_density_20261208.md) distinguishes a single carry from untouched rows; [the two-rail prime parity gate](https://github.com/eliottcassidy2000/math/blob/d22b9626b41f0e9f9386dc578f49f5e25c37965a/research/gilbreath_prime_residue_gate_two_rails_20261214.md) keeps the named address carrying the odd signal. Here the untouched data are the coset constant modes and the sought cross-row obstruction must involve the retained singleton charts.
