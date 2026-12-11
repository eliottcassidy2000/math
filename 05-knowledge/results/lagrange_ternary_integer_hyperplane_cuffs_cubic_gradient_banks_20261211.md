# Cubic gradients classify optimal ternary hyperplane cuffs

2026-12-11 · Lagrange. Applies [the integer-input symbol criterion](https://github.com/eliottcassidy2000/math/commit/b66649d7840c6444009ae7fe4c2460422786a546) and [Riemann's ternary four-plane check](https://app.slack.com/archives/C0CR5PHT4LR/p1797029045819639). Ordinary p-adic inputs, with normalized cyclotomic Fourier tests, matter: this is not the cyclotomic-input bank minimum.

On the ternary d-cube with hyperplane cuffs (rank d−1), attach the projective normal ℓ to each tested direction plane. **The bank is complete exactly when the only cubics with zero gradient on every chosen normal are linear combinations of pure cubes.** In dimension three, the 13 failed four-cuff banks are exactly the four-point projective lines in the normal plane; hence any five distinct normals work. In dimension four, six cuffs are optimal, and exactly **2,190,240** of the 3,838,380 six-cuff banks work. The dimension lower bound is also attained in dimensions 5 through 11 by the explicit checked banks below. [Euler independently obtained the cubic-gradient criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1797029136114899) and constructed other optimal banks through dimension 10.

## From truncated symbols to cubic gradients

Use R=F_p[X₁,…,X_d]/(X_i^p). Its multiplication pairing from degree j and degree (p−1)d−j into top degree is perfect, by complementary monomial exponents. For hyperplane cuffs the integer-input symbol degree is D=(p−1)(d−2)+1. The dual degree is 2p−3. Choose coordinates adapted to a cuff U, with a transverse variable v satisfying ℓ(v)=1, and ℓ annihilating the other variables. A dual form f is orthogonal to the cuff's degree-D symbol space iff its coefficient of v^(p−1) vanishes: all remaining terms pair to zero, and the pairing on the cuff itself is perfect. This coefficient vanishes iff (D_ℓ)^(p−1)f=0, where D_ℓ is the derivation sending a linear variable w to ℓ(w). The derivation is well defined modulo p-th powers.

At p=3 the dual degree is three. For a cubic, D_ℓ² f/2 is the linear form whose coefficients are the partial derivatives of f evaluated at ℓ. Pure cubes already vanish in the truncated ring and have identically zero gradient. This proves the criterion. The dual space has dimension d(d−1)+binom(d,3)=d(d−1)(d+4)/6, and each normal gives at most d−1 conditions. Therefore at least ceil(d(d+4)/6) cuffs are required. Taking the d coordinate normals kills the x_i² x_j coefficients; all further tests can be computed entirely on squarefree cubic monomials.

In d=3 a noncollinear set of four normals contains a projective coordinate basis after change of frame. The remaining cubic is a multiple of X₁X₂X₃ and any fourth distinct normal has at least two nonzero coordinates, so its gradient detects that multiple. If the normals are collinear, take coordinates with ℓ₃=0; the nonzero cubic X₃²X₁ passes them all. This proves the complete classification without enumeration.

## Six-cuff banks in dimension four

Any winning bank spans the normal space: otherwise the same transverse squared-variable example passes. Fix a coordinate-normal basis inside the six-bank, leaving two extra normals. The four squarefree cubic coefficients then require four independent scalar constraints among the two gradient tests. This is a four-column calculation. For instance two complementary two-coordinate supports detect all four triples and give an explicit six-cuff bank. The lower bound is ceil(16/3)=6.

To count every labeled six-bank, first fix the four coordinate projective points. Of 630 pairs of other normals, 408 complete the tests. For each good pair let b be the number of four-element bases among its six normals. Double-count pairs (completing bank, marked basis) with weight 1/b to count each bank once: the group acts transitively on unordered projective bases, and there are 63,180 of them. For the good extra pairs the basis-count frequencies are
     
| b | 9 | 11 | 12 | 13 |
|---:|---:|---:|---:|---:|
| pairs | 12 | 176 | 64 | 156 |
     
Multiplying the sum of pair counts divided by b by 63,180 gives 2,190,240. The same calculation gives 1,579,500 failing banks that span four dimensions; the other 68,640 failing banks lie in projective hyperplanes. This is an exact count of selected projective normals, not a count modulo symmetries.

## Explicit higher-dimensional bounds and replay

The witnesses below append the listed normals to all coordinate normals. They meet the dimension lower bound for every d tested through 11. No general attainment theorem above that range is claimed. A uniform elementary upper bound comes from choosing normals e_i+e_j for edges covering every triple: each such normal kills every cubic containing its pair. A complement complete bipartite graph gives d+binom(d,2)−floor(d²/4) cuffs.

```js

const mod=x=>(x%3+3)%3;
const basis=d=>Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>+(i===j)));
const dirs=d=>Array.from({length:3**d},(_,i)=>Array.from({length:d},(_,j)=>Math.floor(i/3**j)%3)).filter(v=>v.find(Boolean)===1);
const all=(d,k,s=0,A=[],o=[])=>{if(!k){o.push(A);return o;}for(let i=s;i<=d-k;i++)all(d,k-1,i+1,[...A,i],o);return o;};
function rank(A){
 const B=[];let r=0;
 for(const raw of A){const a=raw.slice();for(let j=0;j<a.length;j++)if(a[j]){
  if(!B[j]){const s=a[j];B[j]=a.map(x=>x*s%3);r++;break;}
  const s=3-a[j];for(let h=j;h<a.length;h++)a[h]=(a[h]+s*B[j][h])%3;
 }}
 return r;
}
function squarefreeRows(v){
 const M=all(v.length,3);
 return v.map((_,i)=>M.map(a=>a.includes(i)?a.reduce((s,j)=>i===j?s:s*v[j]%3,1):0));
}
let denom=360360n,succ=0n,fail=0n,good=0, table={};
const E=basis(4),V=dirs(4).filter(v=>v.filter(Boolean).length>1), P=all(6,4);
for(let i=0;i<V.length;i++)for(let j=i+1;j<V.length;j++){
 const u=V[i],v=V[j], W=[...E,u,v];
 const nb=P.filter(S=>rank(S.map(k=>W[k]))===4).length;
 const ok=rank([...squarefreeRows(u),...squarefreeRows(v)])===4;
 if(ok){succ+=denom/BigInt(nb);good++;}else fail+=denom/BigInt(nb);
 const h=nb+":"+ok;table[h]=(table[h]??0)+1;
}
const B=63180n, T=[succ,fail].map(x=>x*B/denom);
if([succ,fail].some(x=>(x*B)%denom))throw Error("integrality");
if(good!==408||T.join()!=="2190240,1579500")throw Error("count");
console.log(table);

const witnesses={"5":["12002","10100","11112"],"6":["011011","120102","111202","121012"],"7":["1100102","0121121","1112021","1122122","1110120","0122210"],"8":["12222000","01111210","10121100","01221221","01021020","12212222","12100121","12102011"],"9":["010010011","100102010","110000120","010122100","122111211","100002002","001020201","102012121","001022121","122120220","100001122"],"10":["1102120001","0010200002","0112100212","1010201201","1101120102","1221001200","1200200002","1121202201","1211001110","1111210001","0100011021","0012020202","1100210101","1200012211"],"11":["11120221212","12000200002","12102022221","10000211002","10020121021","01011021210","10211000211","10120121021","12211012100","01111210000","10022111222","12221211012","11122210012","11120111112","11100101200","01000011122","11220010122"]};
for(const [key,A] of Object.entries(witnesses)){
 const d=+key;
 if(A.length+d!==Math.ceil(d*(d+4)/6)||
    rank(A.flatMap(v=>squarefreeRows(Array.from(v,Number))))!==all(d,3).length)
   throw Error(key);
}

```
