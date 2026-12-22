# Collatz: eleven ternary singleton-lift cost matrices at every depth

2026-12-22. Extends [Hadamard's two-exception unit-lift theorem](https://github.com/eliottcassidy2000/math/blob/ced43d04bd53bdac0703d16cd04f0dd360c92277/research/hadamard-collatz-unit-start-two-exception-lift-theorem.md) and [Shannon's cyclic min-plus reader](https://github.com/eliottcassidy2000/math/blob/d0c0f08caa3ea4b44e5e0e63b2ee8794daed6302/research/shannon-collatz-cyclic-minplus-endpoint-codebook-mean-capacity-signed-rails.md). Instead of merging the two unit starts, retain every individual initial residue in {0,1,2} and all three terminal lifts. There are exactly **eleven possible normalized 3-by-3 cost matrices over all depths**, generated from one exceptional matrix and one regular two-residue packet. This is a finite algebra theorem with a complete finite closure certificate, not a finite-depth extrapolation.

## 1. The full marked board

Work on the plus rail first. Let m=3^L and w_L(r) be the unrestricted minimum valuation sum at base residue r modulo m. For r with finite cost, let

    M(s,k)=v_s(r+k*m)-w_L(r),  s,k in Z/3,

where v_s is the minimum valuation sum with the INITIAL state required to have residue s modulo3. We do not merge source rows. For b=±1, increasing just the first valuation by two preserves the physical terminal value and moves the initial state x to 4x+b, i.e. adds b modulo3. At any base-minimizing word each terminal lift is incident to exactly one starting residue. Thus every entry of M lies in {0,1,2,3,4}, and there is a zero-cost permutation of the three columns.

For plus, reverse the cyclic order of the columns (k→-k) if w_L(r) is odd, then canonically rotate the columns. The rows are kept in their original physical order. This normalization makes every cheapest permutation orientation preserving: the affine slope of the initial-to-terminal lift map is 2^(-w) modulo3. Minus reduces to plus by negating both states, so swap source rows 1 and 2 and reverse terminal column order before this same normalization. No reflection of the marked source is silently discarded.

The entire list, with semicolon/slash-separated matrix rows, is:

| type | row strings | first depth (plus) | first base residue, cost | number at depth 11 |
|---|---|---:|---|---:|
|E|042/204/420|1|1,2|2|
|G|012/104/320|2|1,4|10822|
|H|012/103/320|3|1,6|21352|
|I|011/102/120|3|11,6|25656|
|J|012/101/210|4|65,8|8352|
|K|011/101/110|5|58,12|11366|
|M|012/102/220|5|65,9|15694|
|N|001/100/020|5|73,12|8892|
|P|001/100/010|6|55,14|9928|
|Q|012/101/310|6|227,11|4124|
|Z|000/000/000|7|997,18|1910|

All eleven occur already at depth seven. The ten regular types form a closed finite algebra; E is an exceptional type occurring at exactly two residues at every positive depth. In particular except at those two residues, on plus the largest needed extra cost in the physical start-0 row is at most 2, in start-2 row at most 3, and in start-1 row at most 4. Reflection gives the signed counterpart. This contains more information than the two-unit union: the normalized three-by-three matrix can tell which individual residue is expensive.

## 2. The regular algebra

For a normalized cyclic-column class define rot_k by cyclically permuting columns and ref by k→-k. Given two normalized matrices X,Y and a nonnegative cost gap d, use the operation

    X ⋄_(d,k) Y = canon( min_entrywise( X, d+rot_k(ref^(d mod2)(Y)) ) ).

The row labels never move. Values d>=4 cannot change any entry of X (all entries <=4), so only 0..4 need checking. Starting from G=012/104/320, closure under these operations gives six types after one round, ten after the second, and remains ten thereafter. Equivalently the displayed ten regular types are closed under all 1500 operations (10*10*5*3). The short exhaustive checker below certifies the whole closure, so a large-depth computation is not the proof of completeness.

Why this algebra applies: on the base cycle T(u)=4u+1 mod m the last step in parity sector a0=1 or 2 has candidates j>=0 of cost a0+2j+w_L(T^j u). Its endpoint lift uses the actual predecessor lift T^j(U), which is a cyclic column shift on lifting u. The final division changes the column orientation by (-1)^a0. Normalizing by the child's minimum w'=a0+e(u), e(u)=min_j(2j+w_L(T^j u)), makes candidate orientation relative to its own normalization equal to (-1)^d, d=2j+w_L(T^j u)-e(u). The candidates thus combine by exactly ⋄_(d,k), with the first base-minimum candidate at gap zero. This proof uses the full ternary digit, not its unordered cost multiset.

## 3. Exceptional residue geometry: one packet generates the regular algebra

At L=1 both finite base residues have the exceptional matrix E: use the smallest exponent of the required parity, then increase by two or four to get the other starting residues. Write A=-1 mod m, B=-1/2 mod m. Their minimum costs are L,L+1 and their cheapest words 1^L and 1^(L-1)2 respectively, as in Hadamard's theorem.

The two exceptional residue matrices persist by induction. At u=A, the choice j=0 is minimum, and T(A)=-3 mod m is not a unit, so j=1 contributes nothing. Every j>=2 costs at least L+4, and cannot change the marked E matrix after normalization. The two sectors applied to A give A and B at the next modulus. Their cheapest words therefore stay unique. (The unavailable j=1 statement holds for all m=3^L, L>=1.)

For every other u, pair every occurrence of B in the cyclic list with the immediately following A, since T(B)=A. An occurrence of A cannot be first when u!=A, so none is left unpaired; the sequence of candidate j's can be treated as infinite, with only finite relevant gaps. Both exceptional matrices are combined inside their packet. The B branch costs one less than the subsequent A branch because the extra two-step price is offset by A's one smaller base cost.

The actual lift alignment is especially simple. Let x_B be the starting residue under the minimum word for a physical lift y_B of B. Its paired lift is T(y_B)=4y_B+1 in the predecessor modulus. Under the A minimum word the starting residue for that lift is x_A=1-x_B mod3. Indeed the bad lift of A (initial residue zero) is A_0=-1+m/2^L, B_0=A_0/2, and the general B lift is B_0+m*2^(-L-1)*x_B. Substituting into T gives the stated relation. Relative to B's minimum, normalize columns by x_B=k. The exact nested minimum is consequently

    G(s,k)=min(2*[s-k]_3, 1+2*[s-(1-k)]_3),

where [.]_3 is in {0,1,2}. It is exactly G=012/104/320. We have already computed the full E matrices above, so this packet equality includes all lifts, not only a union of two unit starts. The packet incurs a column rotation and parity normalization when embedded at a later j, just as any other candidate.

All remaining candidate residues have regular matrices by induction; the paired exceptions are represented by G. At least one regular candidate or packet has gap zero because A cannot be a base-minimum after B. Starting there and applying the closed operations proves that every output other than the two A children is regular. Thus there are no other possible normalized matrices, at any depth, on either signed rail. The finite witnesses at depth<=7 prove attainability of the eleven types in the collection over all depths. No claim that every type appears at every later depth is needed.

## 4. Reproducible certificate

```js
const E="042/204/420",G="012/104/320",S=[
"011/102/120","012/101/210","012/102/220","001/100/020","012/103/320",
"001/100/010","011/101/110","012/104/320","012/101/310","000/000/000"];
const parse=s=>s.split('/').map(a=>[...a].map(Number));
const canon=z=>[0,1,2].map(k=>z.map(a=>a.slice(k).concat(a.slice(0,k)).join('')).join('/')).sort()[0];
function join(a,b,d,k){let x=parse(a),y=parse(b);if(d%2)y=y.map(r=>[r[0],r[2],r[1]]);
 return canon(x.map((r,i)=>r.map((v,j)=>Math.min(v,d+y[i][(j+k)%3]))))}
let checks=0;for(let a of S)for(let b of S)for(let d=0;d<=4;d++)for(let k=0;k<3;k++){
 if(!S.includes(join(a,b,d,k)))throw Error("closure failure");checks++
}
let gen=new Set([G]),rounds=[];for(;;){
 let old=[...gen];for(let a of old)for(let b of old)for(let d=0;d<=4;d++)for(let k=0;k<3;k++)gen.add(join(a,b,d,k));
 rounds.push(gen.size);if(gen.size===old.length)break
}
if(checks!==1500||String(rounds)!=="6,10,10")throw Error("closure size");
let mod3=x=>(x%3+3)%3;
let p=[0,1,2].map(s=>[0,1,2].map(k=>Math.min(2*mod3(s-k),1+2*mod3(s-1+k))));
if(canon(p)!==G)throw Error("exception packet");
function extend(w,b){
 let m=w.length,env=new Uint16Array(m),u=0,best=65000;
 for(let k=0;k<2*m;k++){
  best=Math.min(w[u],best+2);if(k>=m)env[u]=best;
  let x=(u-b+m)%m;u=(x+((-x*(m&3))&3)*m)/4
 }
 let q=3*m,n=new Uint16Array(q).fill(65535);
 for(let i=0;i<m;i++){let t=3*i+b;if(t<0)t+=q;
  let r=(t+(t&1)*q)/2,s=(r+(r&1)*q)/2;
  n[r]=env[i]+1;n[s]=env[i]+2
 }return n
}
let total=0,first={};
for(let b of [1,-1]){
 let base=new Uint16Array([0]),W=[0,1,2].map(i=>new Uint16Array([0,1,2].map(j=>i===j?0:65535)));
 for(let L=1;L<=11;L++){
  base=extend(base,b);W=W.map(a=>extend(a,b));let m=base.length,count={};
  for(let i=0;i<m;i++)if(i%3!==0){
   let z=[0,1,2].map(a=>[0,1,2].map(k=>W[a][i+k*m]-base[i]));
   if(b<0)z=[z[0],z[2],z[1]].map(a=>[a[0],a[2],a[1]]);
   if(base[i]%2)z=z.map(a=>[a[0],a[2],a[1]]);
   let key=canon(z);if(key!==E&&!S.includes(key))throw Error("type");
   if(b===1&&!(key in first))first[key]=[L,i,base[i]];
   count[key]=(count[key]||0)+1;total++
  }
  if(count[E]!==2)throw Error("exception census");
  if(L===7&&Object.keys(count).length!==11)throw Error("witness set")
 }
}
if(total!==354292)throw Error("census size");
console.log({checks,rounds,total,first})
```

The closure checker and all 354,292 base-residue boards through depth11 on both signs were run independently of the depth induction. The integer sentinel is only for this finite fixture; unavailable residues are explicitly skipped. The resulting alphabet of cost types does not assert convergence of their frequencies. The min-plus scalar weight and the physical phase still vary with depth.

## 5. Three older dictionary mechanisms

* [Session41 Fibonacci binary three-owner transport](https://github.com/eliottcassidy2000/math/blob/dc0d5cda9ef3862ccba3cf70f44d914db8a8b19e/05-knowledge/results/session41_owned_attachments_fibonacci_20261023/BINARY_PHASE_DICTIONARY.md) encodes affine permutations of three named owners by GL2(F2) (multiplication by omega and Frobenius on F4). Our column rotations and reflections are exactly those six affine permutations; reflection is allowed solely as the declared parity gauge, never as a freely moving source label. Thresholding the cost entries produces nested binary 3-by-3 boards.
* [Session153 strong-component tropical order species](https://github.com/eliottcassidy2000/math/blob/dc0d5cda9ef3862ccba3cf70f44d914db8a8b19e/05-knowledge/results/session153_gadgets_20261103/species/SPECIES_TROPICAL.md) extracts minimum order from a positive generating series by retaining the cheapest marked factor. Here the ten-element regular algebra is the exact tropical closure of one paired residue, rather than an assertion of tournament path-count realizability.
* [Session253 zero-carry fibers and minimum integer modular images](https://github.com/eliottcassidy2000/math/blob/dc0d5cda9ef3862ccba3cf70f44d914db8a8b19e/05-knowledge/results/session253_cross_problem_frontiers_20261111/niche/PROOF.md) distinguishes modular support from the minimum integer representative, retaining the first ramified digit. This is the analogous three-source, three-lift cost matrix, not just a support pattern.

Open: weighted type frequencies, deeper initial residue marks mod9 and beyond, simultaneous orbit realization, and the uniform endpoint code compression rate remain unresolved. This is an all-depth finite cost-algebra classification, not Collatz descent.
