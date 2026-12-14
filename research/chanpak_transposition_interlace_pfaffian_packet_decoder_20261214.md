# Joint Pfaffian decoder for two transposition closing packets

[Euler's interlace test](https://github.com/eliottcassidy2000/abstract-structures/blob/95d5746657b1fefdb3786524a9ce6f20d33795aa/cards/marked-ray-escape/chanpak-two-packet-transposition-interlace.md) turns the two-row switching case into complementary nonsingularity of a single binary chord matrix A. Instead of enumerating the subsets, use a single joint polynomial. This yields a one-sided randomized decoder and an exact witness on success, including any prescribed chord colors.

## Preserve both determinants in one polynomial

Let m be the number of switches, necessarily even for any success except the empty case. Work in characteristic two and set D=diag(x_1,…,x_m). Expand the Pfaffian of

    A + D A D.

Each perfect matching in the expansion selects either the unmarked term or the x_i x_j term on each of its edges. The coefficient of the monomial whose support is S is exactly

    Pf(A[S]) Pf(A[complement of S]).

Indeed selecting a marked term colors both ends red, and no other edge can touch those ends. Summing separately over the two matching sets gives the displayed product; in characteristic two there are no signs to track. It follows that the polynomial is nonzero iff the supported Hamilton base splits into two Hamilton packets after switches. This is a concrete instance of the Pfaffian union mechanism for [linear delta-matroids](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.STACS.2025.62), with the two delta-matroids both represented by the same situated chord matrix.

For per-chord color restrictions put Boolean allowances r_i and b_i on red and blue. Evaluate instead the alternating matrix

    B_ij = A_ij (b_i b_j + r_i r_j x_i x_j).

The same expansion discards exactly the forbidden colors. Evaluate over a field of size at least m/epsilon. The polynomial is multilinear of degree at most m, and [Schwartz's identity-testing bound](https://pages.cs.wisc.edu/~cs787-1/Schwartz1980.pdf) gives false-negative probability at most epsilon if a split exists. There are no false positives. Test by a determinant, since det B=Pf(B)^2. The empty set of switches yields the usual empty determinant and needs no randomization.

## Extract a verified split from one successful evaluation

Fix the field sample after a nonsingular evaluation. At chord i, the current row/column is the sum of its two forced-color versions. The Pfaffian is linear in the incident entries of a vertex, so at least one version is nonsingular. Test it, keep one nonsingular choice, and continue. No new sampling is used. When all colors are fixed, check both principal blocks over F2 (or count the two literal cycles) to certify the witness.

This takes O(m³) field operations, including extraction. Write a changed row as adding e_i d^T+d e_i^T to B. For inverse Y of an invertible alternating B, Y is alternating too. The determinant ratio for the rank-two update is (1+d^T Y e_i)^2: apply the matrix determinant lemma, whose 2-by-2 factor is (1+d^T Y e_i) times identity. Test this scalar by a dot product and update Y in O(m²) using the two outer products, as in the replay. This bound concerns the chord decoder; forming the situated A and finding a supported Hamilton base when none is given are separate costs.

## A concrete non-forest obstruction

Draw the chord graph K_(3,3) using endpoint order a,b,c,d,e,f,c,b,a,f,e,d. It has a perfect matching, but each nonsingular induced principal block has size at most two: an induced complete bipartite adjacency has rank at most two. So two such blocks cannot cover all six chords. The forest rule correctly does not extend by merely checking existence of a perfect matching. If oriented support is required in the packet interpretation, insert two unused positions between successive chord ends so successor swaps create neither loops nor opposite arcs; the interlace graph and its nullity tests are unchanged.

The determinant certificate handles marked closing-matrix gluing when all alternating components use at most two rows and a Hamilton base is supplied. It does not give a Hamiltonian decomposition test for long alternating circuits, a proof of ordinary Chan–Pak, or a Gilbreath bound.

Archive moves: the [tournament Tutte/matroid notebook](https://github.com/eliottcassidy2000/math/blob/a8bfdc14029ad0291a7e758a781bc6032d2363b8/04-computation/tournament_matroid_tutte.py) suggested testing one combinatorial carrier rather than a marginal count; the [Petersen independence-polynomial census](https://github.com/eliottcassidy2000/math/blob/555061aa5ed7941c68950ad9bfab58387bfb88cf/04-computation/petersen_independence_poly.py) suggested assigning a monomial to each selected marked set; the [marked Kummer dual-height test](https://github.com/eliottcassidy2000/math/blob/54f73f034e6c0d91a0055a3a3805be73ed09a52a/05-knowledge/results/gauss_absolute_shtuka_source_weave_exact_marked_kummer_height_20261211.md) suggested keeping the two realizations in one comparison frame before reading a joint witness. This is an algebraic finite gluing result, not an absolute shtuka.

The replay uses GF(256) and exact exhaustive binary checks on 1,024 sampled chord diagrams: 140 positive and 884 negative, with one retry across the positive cases. The proof, not the replay, supplies the error bound.

```js
function mul(a,b){let v=0;while(b){if(b&1)v^=a;a=(a<<1)^((a&128)?283:0);b>>=1;}return v;}
function inv(a){if(!a)throw Error('zero');let b=1;for(let j=0;j<254;j++)b=mul(b,a);return b;}
function inverse(B){
 let n=B.length,X=B.map((R,i)=>[...R,...Array.from({length:n},(_,j)=>+(i===j))]);
 for(let j=0;j<n;j++){
  let i=j;while(i<n&&!X[i][j])i++;if(i===n)return null;[X[j],X[i]]=[X[i],X[j]];
  const k=inv(X[j][j]);X[j]=X[j].map(z=>mul(z,k));
  for(let i=0;i<n;i++)if(i!==j&&X[i][j]){const k=X[i][j];X[i]=X[i].map((v,p)=>v^mul(k,X[j][p]));}
 }
 return X.map(x=>x.slice(n));
}
function dot(a,b){let y=0;for(let i=0;i<a.length;i++)y^=mul(a[i],b[i]);return y;}
function witness(A,X){
 const n=A.length;if(n&1)return null;
 const F=A.map((R,i)=>R.map((v,j)=>v?(1^mul(X[i],X[j])):0));
 let Y=inverse(F);if(!Y)return null;let used=Array(n).fill(-1);
 for(let i=0;i<n;i++){
  let pass=false;
  for(let red=0;red<2;red++){
   const row=A[i].map((v,j)=>!v?0:red?(used[j]!==0?mul(X[i],X[j]):0):+(used[j]!==1));
   const d=row.map((v,j)=>v^F[i][j]),p=Y[i].slice(),q=Y.map(R=>dot(R,d)),u=1^dot(d,p);
   if(!u)continue;
   const h=inv(u);Y=Y.map((R,j)=>R.map((v,k)=>v^mul(h,mul(p[j],q[k])^mul(q[j],p[k]))));
   for(let j=0;j<n;j++)F[i][j]=F[j][i]=row[j];
   used[i]=red;pass=true;break;
  }
  if(!pass)throw Error("multilinearity");
 }
 return used;
}
function pass(A,s){
 const V=A.map((_,i)=>i);
 for(const bit of [0,1]){const J=V.filter((_,i)=>s[i]===bit);if(!inverse(J.map(i=>J.map(j=>A[i][j]))))return false;}
 return true;
}
function chart(word,m){
 let ends=Array.from({length:m},()=>[]);word.forEach((v,i)=>ends[v].push(i));
 return ends.map(([a,b],i)=>ends.map(([c,d],j)=>+(i!==j&&((a<c&&c<b)!==(a<d&&d<b)))));
}
let seed=199;const R=n=>(((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>5)%n);
let yes=0,no=0,retries=0;
for(let r=0;r<1024;r++){
 const n=2+R(7),w=Array.from({length:2*n},(_,i)=>i%n);
 for(let j=w.length-1;j>0;j--){const k=R(j+1);[w[k],w[j]]=[w[j],w[k]];}
 const A=chart(w,n);let exists=false;
 for(let j=0;j<1<<n&&!exists;j++)exists=pass(A,w.slice(0,n).map((_,k)=>j>>k&1));
 let got=null,t=0;for(;t<5&&!got;t++)got=witness(A,Array.from({length:n},()=>1+R(255)));
 if(got&&(!exists||!pass(A,got))||exists&&!got)throw Error("witness");
 if(exists){yes++;retries+=t-1;}else no++;
}
if(yes!==140||no!==884||retries!==1)throw Error('census');console.log({yes,no,retries});
```
