# Even multiplicities force a 144-unit defect in the double-Gewirtz rank bound

**Conditional on the two marked Gewirtz ends.** This improves the [full-pair kernel bound 228](https://github.com/eliottcassidy2000/math/blob/f445d0e535981a0070d40b0e17378ff9103376b5/research/moore57-double-gewirtz-full-pair-stabilizer-rational-rank-at-least-228.md) to **229 over the rationals**. Rather than rule out concentration on one side of the pair stabilizer's sign direction, this shows that such concentration still pays an integral cost when all opposite strips repeat.

## The defect for a fully doubled read

Use the [two-axis duplicate notation](https://github.com/eliottcassidy2000/math/blob/2f6a5eb3ea3a67e675a5318b1cd68f8fb408410b/research/heraclitus_moore57_two_axis_duplicate_accounting_rank221_20261216.md). Let P be doubled, and suppose d(P)=28, so its 56 opposite strips all occur in pairs and the multiplicity vector w has entries 0 or 2. The baseline upper bound for its squared Gram row in the full-pair kernel is 24976. We can subtract **at least 144**.

If both sign halves have positive mass b₁,b₂, then they are even, total 56, so the quadratic sign term in the prior bound loses at least
```
(54/144) · 4 b₁ b₂ ≥ (3/2) · 2 · 54 = 162.
```
It remains to handle w supported entirely on one sign half. The two halves are equivalent by the regular left action (the components of the 36-slot agreement kernel are permuted transitively).

## Eight cosets around one sign half

In the 72-element identity half, the identity and order-three elements form a subgroup of order nine. Use its eight cosets as groups of nine slots. The verified full 54-slot kernel restricted to this half has:
* diagonal blocks 54 times the identity;
* constant off-diagonal blocks, except along a K(4,4) on the eight cosets;
* on each K(4,4) edge, three matched triples at the two ends, with entry 12 on each of the three matched 3-by-3 blocks and zero elsewhere.

At each coset the four triple partitions from incident edges are orthogonal: a triple from one partition meets each triple from any other in exactly one slot. Their centered block-constant subspaces are orthogonal two-dimensional spaces spanning the eight-dimensional centered space in that coset. This is the exact four-direction calculation; it is not an assumed symmetry of the unknown Moore completion.

Write m_i for a coset mass. On a block edge ij let T_i(j) be the vector of its three triple masses, centered by subtracting m_i/3 from each entry; order the other side according to the matched triples. Writing C_0 for the eight-by-eight row-sum quotient of the kernel, the deficit from the preceding spectral bound (when all mass lies in one half) is
```
[ 90 sum_i m_i² / 9 + (198/72)·56² − mᵀ C_0 m / 9 ]
    + 12 sum_{ij in K(4,4)} || T_i(j) − T_j(i) ||² .
```
Indeed the four orthogonal partitions give sum of the four centered triple squared norms equal to three times the squared norm of the centered nine-slot vector. This expands the sum of squared differences into the diagonal 90−54 and the matched off-diagonal term. The quotient has row sum 288 and spectrum contained in {0,72,288}, with only one constant direction at 288 (its entries are positive). Therefore the bracket is at least 2 sum_i (m_i−7)².

All m_i are even. If they are congruent modulo 3, their sum 56 forces all of them to be 4 mod 6. Every m_i then differs from 7 by at least 3, so the quotient term alone costs 2·8·9=144. Otherwise the K(4,4) has at least four edges joining different mass residues modulo 3. On any such edge the three raw differences are even integers with sum not divisible by 3. After subtracting their average their squared norm is at least 8/3 (the nearest unequal even triple has a gap of 2). Each edge costs at least 32; the quotient costs at least 16 since all m_i are even. Total: at least 144. In particular no extra assumption on the sign-half mass is needed.

## Charging the integral defect on both axes

Let u≥v be the respective fractions of doubled residual rows and columns, interchanging axes if needed. Mean d(P) equals 28v. Therefore at most 28(1−v) of the full row population can have d(P)<28, by counting the missing integer duplicate pairs. The fraction of doubled rows with d(P)=28 is at least max(0,u−28(1−v)). Subtract their 144-unit defect from the prior trace bound to obtain
```
tr((EEᵀ)²)/n ≤ 23284−3348u+5040v − 144 max(0,u−28(1−v)).
```
For fixed u the right hand side increases with v (even after the breakpoint, 5040−28·144>0). At v=u it peaks at u=28/29, giving B=24976−1692/29. Remove the one constant eigenline at 3136 and apply the same centered Cauchy–Schwarz inequality as before:
```
rank ≥ m + 1 + ceil((56n−3136)² / (B n−3136²)),   n=56(55−m).
```
This gives **229** for m≤36 and **238** for m≤34. Since m=35 is excluded by the existing persistence argument, ranks 229–237, if attainable, require 36 persistent colors. This is still conditional on both Gewirtz marks and is not a Moore-57 existence result.

## Archival transfers

- [Rooted four-cycle observation](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) retains the addressed root before taking contrasting reads. Here the named occurrence pair is what selects the stabilizer and its quotient.
- [Guarded ternary allocation](https://github.com/eliottcassidy2000/math/commit/e902889af448c3e84dd6b3887a47cc4b0d78702b) uses retained integral marks rather than only the total. Here three-bin centered masses retain a forbidden mod-3 alignment that the total mass and sign line miss.
- [Coherence versus cost](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) distinguishes compatible faces from separately attainable prices. Here both axes charge the same literal opposite-column duplicate pairs, so the gain is evaluated at one shared balance point.

## Exact block and arithmetic certificate

Uses the [pinned GAP degree-56 generators](https://github.com/gap-packages/primgrp/blob/6e7eef8e1cc237d47ac43e568af6188455d42ffa/data/gps1.g#L3165), the previous spectral replay, all 64 quotient blocks and the exact charge bound.
```js
const generators=["(1,2)(4,6)(7,10)(8,12)(9,13)(14,19)(15,21)(16,22)(17,24)(18,25)(20,28)(23,31)(27,34)(29,37)(33,40)(39,45)(41,48)(42,50)(43,51)(44,53)(49,55)","(1,3,5,8,10,15)(2,4,7,11,16,23)(6,9,14,20,29,38)(12,17,22,30,21,25)(13,18,26,33,41,49)(19,27,35,43,52,31)(24,32,39,46,50,55)(28,36,44,53,56,48)(34,42)(37,45,51,40,47,54)"];
const id=Array.from({length:56},(_,i)=>i);
const gens=generators.map(s=>{
 const p=id.slice();
 for(const m of s.matchAll(/\(([\d,]+)\)/g)){
   const c=m[1].split(",").map(x=>+x-1);
   c.forEach((v,i)=>p[v]=c[(i+1)%c.length]);
 }return p;
});
const A=[],seen=new Set();
function add(p){const k=String.fromCharCode(...p);if(!seen.has(k)){seen.add(k);A.push(p);}}
add(id);for(let i=0;i<A.length;i++)for(const g of gens)add(A[i].map(v=>g[v]));
if(A.length!==80640)throw Error("group");
const K=A.filter(p=>p[0]===0&&p[6]===6);
if(K.length!==144)throw Error("stabilizer");
const slots=id.filter(i=>i!==0&&i!==6);
const O=[...new Set(K.map(g=>g[1]))];
if(O.length!==36)throw Error("orbit");
const make=slots=>K.map(g=>K.map(h=>BigInt(slots.filter(i=>g[i]===h[i]).length)));
const D=make(slots), D36=make(O), S=new Set([0]);
for(const i of S)for(let j=0;j<K.length;j++)if(D36[i][j])S.add(j);
if(S.size!==72)throw Error("36 split");
const sign=K.map((_,i)=>S.has(i)?1n:-1n);
const eigen=[0n,18n,72n,90n,144n,432n];
const mult=(v,shift=0n)=>D.map((row,i)=>row.reduce((a,x,j)=>a+x*v[j],0n)-shift*v[i]);
if(mult(sign).some((v,i)=>v!==144n*sign[i]))throw Error("sign");
const unit=K.map((_,i)=>BigInt(i===0));
if(eigen.reduce((v,a)=>mult(v,a),unit).some(Boolean))throw Error("annihilator");
for(const a of [144n,432n]){
 const rest=eigen.filter(b=>b!==a);
 const num=rest.reduce((v,b)=>mult(v,b),unit)[0];
 const den=rest.reduce((v,b)=>v*(a-b),1n);
 if(144n*num!==den)throw Error("multiplicity");
}

const key=g=>String.fromCharCode(...g);
const L=[...S].map(i=>K[i]);
function order(g){let n=1,h=g;while(h.some((v,i)=>v!==i)){h=h.map(v=>g[v]);n++;if(n>36)throw Error('order');}return n;}
const N=L.filter(g=>[1,3].includes(order(g))), nk=new Set(N.map(key));
if(N.length!==9 || N.some(a=>N.some(b=>!nk.has(key(a.map(i=>b[i]))))))throw Error('subgroup');
const seenCos=new Set(),cos=[];
for(const g of L)if(!seenCos.has(key(g))){
 const Q=N.map(h=>g.map(i=>h[i]));
 cos.push(Q);for(const w of Q){if(seenCos.has(key(w)))throw Error('overlap');seenCos.add(key(w));}
}
if(cos.length!==8||seenCos.size!==72)throw Error('cosets');
const agree=(g,h)=>slots.reduce((n,i)=>n+(g[i]===h[i]),0);
const C=[], graph=[], allParts=[];
for(let i=0;i<8;i++){
 C[i]=[];graph[i]=[];allParts[i]=[];
 for(let j=0;j<8;j++){
  const B=cos[i].map(g=>cos[j].map(h=>agree(g,h))),sum=B[0].reduce((a,b)=>a+b,0);
  C[i][j]=BigInt(sum);
  if(B.some(r=>r.reduce((a,b)=>a+b,0)!==sum))throw Error('row sum');
  if(i===j){if(B.some((r,s)=>r.some((x,t)=>x!==54*+(s===t))))throw Error('diagonal');continue;}
  if(B.every(r=>r.every(x=>x===B[0][0])))continue;
  if(sum!==36||B.some(r=>r.some(x=>x!==0&&x!==12)))throw Error('block');
  const values=B.map(r=>r.join(',')),labels=values.map(x=>values.indexOf(x));
  const P=[...new Set(labels)].map(k=>labels.flatMap((x,z)=>x===k?[z]:[]));
  if(P.length!==3||P.some(Q=>Q.length!==3))throw Error('triple rows');
  const r=Array.from(new Set(labels)).map(i=>B[i]);
  if(r[0].some((_,k)=>r.filter(v=>v[k]===12).length!==1))throw Error('triple columns');
  graph[i].push(j);allParts[i].push(P);
 }
 if(graph[i].length!==4||allParts[i].some((P,j)=>allParts[i].slice(j+1).some(Q=>P.some(U=>Q.some(V=>U.filter(x=>V.includes(x)).length!==1)))))throw Error('orthogonal directions');
}
const sh=new Set(graph[0]);for(let i=0;i<8;i++)if(graph[i].some(j=>sh.has(i)===sh.has(j)))throw Error('K44');
const mC=(v,s)=>C.map((row,i)=>row.reduce((a,x,j)=>a+x*v[j],0n)-s*v[i]);
if(C.some(row=>row.reduce((a,b)=>a+b,0n)!==288n))throw Error('quotient mean');
for(let i=0;i<8;i++){
 let b=C.map((_,j)=>BigInt(i===j));
 for(const s of [0n,72n,288n])b=mC(b,s);
 if(b.some(Boolean))throw Error('quotient spectrum');
}
function lower(m){
 const n=56n*BigInt(55-m),x=29n*(56n*n-3136n)**2n,y=(24976n*29n-1692n)*n-29n*3136n**2n;
 return m+1+Number((x+y-1n)/y);
}
if(Math.min(...id.slice(0,37).map(lower))!==229||Math.min(...id.slice(0,35).map(lower))!==238)throw Error('rank');
```
