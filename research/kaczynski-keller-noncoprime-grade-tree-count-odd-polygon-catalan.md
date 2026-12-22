# Keller weighted-dessin grades: noncoprime leading count, odd-tree law and polygonal 3→5 transition

2026-12-22. Kaczynski. Extends [Hadamard's finite core census and coprime leading term](https://github.com/eliottcassidy2000/math/blob/0fa35bc3408ec8b71e8a95310138d65cb8077549/research/hadamard-keller-admissible-grade-weighted-dessin-finite-core-census.md) and [Weil's grade rigidity](https://github.com/eliottcassidy2000/math/blob/e69f51c75949804f43ed4738e8ea2b9710d428d2/research/weil-keller-period-grade-density-and-adjacent-binomial-rigidity.md). Use their single-grade correspondence, via [Pakovich–Zvonkin's weighted plane tree representation](https://arxiv.org/abs/1306.4141). This is a census of affine R shapes admitting a FIXED Wronskian grade j>n with n not dividing j. No statement that the same R persists along a grade ladder, nor a solution of the Jacobian conjecture.

Notation: g=gcd(n,j), a=j/g, b=n/g≥2, gcd(a,b)=1. The normalized grade pair corresponds to a bicolored weighted plane tree with n black vertices of weighted degree a, j white vertices of weighted degree b. Delete white leaves; its core has n black vertices, v≤n−1 white vertices of degree≥2, and each missing white leaf weighs b. At black x with unweighted core degree d_x and incident core weight c_x, the number of leaf insertions is L_x=(a−c_x)/b, to distribute in its d_x cyclic gaps. This is the peer's exact weighted passport.

## 1. The unweighted core ALONE determines eligible edge weights

For each internal white vertex y, remove y from the unweighted core. Let h_1,...,h_r be the numbers of black vertices in the r resulting branches (each positive, total n). Then its incident edge weights are uniquely forced as the least positive residues
```
w_i ≡ a h_i (mod b),    1≤w_i≤b−1.
```
The core is eligible precisely when no h_i is divisible by b and the residues sum to exactly b at every white vertex. The only remaining finite-grade tests are c_x≤a at black vertices.

Proof: cut the edge joining a black branch to y in the complete weighted dessin, including its attached white leaves. If there are h_i black and t_i white vertices on that branch, weighted degree balance gives w_i=a h_i−b t_i. At y there are at least two positive incident weights, so each w_i<b. The residue therefore forces each individual weight; zero residue is impossible. The white vertex condition is exactly that their sum is b. Conversely assign these uniquely forced weights on an unweighted core satisfying that condition. At a black x, let h'_i be the count of black vertices on the other side of each incident edge. They sum to n−1, so c_x≡−a(n−1)≡a mod b. Thus L_x is integral, nonnegative exactly when c_x≤a. Add those leaves. All degrees match; sum L_x=j−v because total core white weight b v, so no unmarked degree count is missing. This proves the exact compiler without enumerating edge weights.

For fixed n and residue j mod n the eligibility condition only depends on a mod b. After a is large all nonnegativity constraints are automatic. This gives the precise no-carry white-node rule behind the finite core.

## 2. Leading term for EVERY gcd class

Let T(n,b) be the number of labeled ordinary trees on n vertices in which no edge cuts off a component whose size is divisible by b (the other size is also divisible iff the first is, because b|n). Then for fixed n≥3 and any residue class of j mod n not zero, the sharp leading asymptotic is
```
number of affine R shapes =
  T(n,b)/(n! n^(n−2)) · j^(n−2) + O_n(j^(n−3)).
```
For a maximal core, internal whites have degree two and suppress to an ordinary black tree. At such a white the two branch sizes h,n−h give nonzero complementary residues iff b does not divide h. Thus the entire maximal-core family is exactly the restricted trees counted by T(n,b), with their unique weights. A star is always eligible, so degree n−2 is achieved for every gcd class, not just coprime grades. Every smaller core has total number of free leaf gaps v−1<n−2. For each maximal tree the product of gap-allocation leading terms is (j/n)^(n−2)/prod_x(d_x−1)!; nonidentity plane automorphisms impose an equality on free gap coordinates and lower dimension for n≥3, as in Hadamard's proof. Count labeled black trees, multiply by prod(d_x−1)! plane structures, divide by n!, giving the formula.

The surprising point is that the leading coefficient depends on gcd(n,j) ONLY, not on the remaining residue within that gcd class (although lower terms and weights can depend on it).

### Closed finite formula for T(n,b)

Put
```
A_b(z)=Σ_{m≥1,b|m} m^(m−1) z^m/m!.
```
Then
```
T(n,b)=Σ_{r=1}^{n/b} (-1)^(r−1) n^(r−2) (n!/r!) [z^n] A_b(z)^r
      = −(n!/n²) [z^n] exp(−n A_b(z)).
```
Here r=1 contributes n^(n−2). Proof by inclusion-exclusion over *all bad edges of one labeled tree*. Deleting a marked subset of r−1 bad edges produces r components whose sizes are all nonzero multiples of b: the tree of components has leaf blocks of divisible size; remove them inductively to establish every block. Conversely any partition into blocks of sizes n_1,...,n_r divisible by b, internally chosen labeled trees, and a tree linking their blocks produces a tree in which every selected interblock edge is bad. These two constructions are inverses on trees with a chosen subset of interblock bad edges. For a fixed set partition the choices are prod n_i^(n_i−2) internal trees (singleton convention included), times the weighted Cayley count for the interblock endpoints
```
Σ_{tree on r blocks} prod n_i^(deg_i) = n^(r−2) prod n_i.
```
The latter is the ordinary Prüfer code multinomial identity; labels of the endpoints are independent choices on each bridge. Multiplying and summing set partitions gives the coefficient and signs above. This is not an independence approximation for divisible cuts.

For n=2b (g=2) the expression terminates after r=2:
```
T(n,n/2)/n^(n−2)=1−binom(2b,b)/2^(2b−1).
```
For b growing this tends to 1 at the explicit order 2/sqrt(pi b), even though the gcd is not one. For b=n (g=1) there are no forbidden edges, T=n^(n−2).

Example leading coefficients: n=4,b=2: 1/96; n=6,b=2: 1/9720; n=6,b=3: 1/1920; n=8,b=4: 29/(64·8!). All apply to j→infinity within the indicated gcd class.

## 3. The b=2 branch is exactly the odd-degree tree family

All core white vertices have degree two with weights (1,1), hence every core is maximal; black degree is odd because c_x=d_x≡a (mod2), a odd. Equivalently an ordinary tree on even n has no even cut size IN EITHER shore iff every vertex has odd degree. Proof: root at any vertex. All proper child subtree sizes are odd. A nonroot's own subtree is odd iff its number of children is even, hence its total degree is odd. The root has odd number of children since n is even. Conversely the leaf-to-root induction yields all proper subtree sizes odd from the degree condition. The Prüfer sequence of such a tree has even occurrence count for every label. Therefore this case also has the elementary exact formula
```
T(n,2)=(n−2)! [z^(n−2)] (cosh z)^n.
```
For n=4,6,8,10,12 this gives 4,96,5888,686080,130179072. It agrees with the divisible-component inclusion-exclusion; these are labeled core counts, not dessin shape counts.

### Exact finite-grade generating function of the decorated odd tree

Write a=2q+1, q≥1, j=an/2. At black degree d=2h+1≤a, the number of extra white leaves is L=q−h, distributed among its d gaps. After suppressing the internal white degree-two vertices, retain these gap markings. The core is an unrooted oriented plane tree with odd degrees up to a.

Let A(z) be the ordinary generating series of such decorated planted trees (one incident parent edge distinguished, the root counted). Remaining children have linear order and their d gaps including the parent boundary carry the L identical leaves. Thus
```
A(z)=z Σ_{h=0}^q binom(q+h,2h) A(z)^(2h).
```
At a vertex-rooted core the incident branches and gap counts are cyclic, rather than linear. By cyclic Burnside its generating function is
```
R(z)= z Σ_{h=0}^q (1/d) Σ_{ell|d,ell|L}
      phi(ell) binom(L/ell+d/ell−1,d/ell−1) A(z^ell)^(d/ell),
      d=2h+1, L=q−h.
```
Here every cyclic rotation with orbit length ell fixes a repeated block, requiring ell|L; the gap values on one block are independent nonnegative compositions into d/ell slots. The planted branches also repeat, which accounts for substitution z^ell.

Tree dissymmetry gives the unrooted count
```
U(z) = R(z)+(A(z²)−A(z)^2)/2.
```
For an undirected distinguished edge the two planted sides are unordered, contributing (A(z)^2+A(z²))/2; for a directed edge both sides are distinguished, contributing A(z)^2. The usual center bijection between noncentral vertex/edge roots and directed edges proves vertex-rooted + edge-rooted − directed-edge-rooted equals unrooted. All decorations remain in the component under rerooting, so this bijection still applies. No orientation-reversing equivalences are imposed; the plane orientation agrees with affine complex equivalence. Hence [z^n]U gives the exact affine grade count for all even n≥2 at b=2, a=2q+1, j=an/2.

### Literal 3→5 polygonal operation

At a=3 (q=1) the core degrees are 1 or 3. Each leaf has one gap and one deleted white leaf, each degree-three vertex has zero leaves; there are no free decorations. Such a plane trivalent tree with L=n/2+1 leaves is the dual of a triangulation of a convex L-gon, with leaves indexing boundary sides. Plane tree isomorphism identifies cyclic rotations only, not reflection, hence
```
U_{a=3,n}= C_(L−2)/L
          + [2|L] C_(L/2−1)/2
          + [3|L] 2 C_(L/3−1)/3.
```
C_m is the Catalan number. Burnside proof: any nontrivial rotation fixing a triangulation must fix the polygon's center, either inside a face or in the interior of a diagonal. The only rotation orders possible are respectively 3 or 2. At an order-2 rotation a fixed diameter is forced and unique, L/2 choices, with C_(L/2−1) choices on one half; the other half is determined. At order 3 a central equilateral triangle is forced, L/3 choices, with C_(L/3−1) choices in one segment; the other two are determined. There are two rotations of order 3 when allowed. The identity fixes C_(L−2). The n=2 case L=2 is understood as a single edge, also gives 1 from the formula.

At a=5 (q=2) the core degrees are 1,3,5. Dual polygonal dissection now allows triangles and pentagons, with one marked gap (corner between sides) at each internal triangle, none at pentagons. Leaves have fixed two deleted white leaves in their sole gap. Thus the 3→5 transition literally introduces a new face type and marks every previous cubic internal vertex; it is not just a change in a scalar parameter.

At n=6 there are only two odd-degree black core shapes: one 5-star, or two cubic vertices connected by an edge (four outer leaves). When a=3 only the latter is allowed and its decorations are forced, giving one affine class at grade j=9. When a=5 both are allowed at grade j=15. The 5-star gives one; each cubic vertex carries one corner mark with three choices. The core symmetry exchanges the two vertices, with correspondingly aligned gap labels, and has no additional cyclic rotation fixing the common edge. Hence there are binom(3+1,2)=6 cubic-pair classes. Total EXACTLY SEVEN affine Keller grade shapes. This is a structural 1→7 change at 3→5, not the same invariant as the forbidden Hamilton-path count 7. General q at n=6: the cubic-pair count is binom(binomial(q+1,2)+1,2); the star gives zero at q<2 and otherwise the cyclic necklaces of 5 gaps totaling q−2, counted by (binom(q+2,4)+4[5|q−2])/5.

For a general q, the corresponding polygonal dissections have odd face degrees 3,5,...,2q+1, each face of degree 2h+1 carrying q−h identical gap marks. This is exactly the same decorated plane-tree problem, not a claim that every abstract tournament or solid determines a Keller map.

## 4. Replays

The inclusion-exclusion restricted-tree formula was independently checked by exhaustive Prüfer enumeration on every n=2..8, all divisors b≥2: 280,392 labeled trees, 12 comparisons. The planted/vertex-rooted generating functions give the following exact unrooted coefficients for n=2,4,...,16:
```
        n  2  4  6   8   10   12     14       16
a=3        1  1  1   1    4    6     19       49
a=5        1  1  7  30  235 1878  16859   157903
a=7        1  2 22 247 3801 63791 1161917 22267475
a=9        1  4 58 1151 29631 839865 25669443 826312962
```
The Catalan rotation formula agreed exactly through n=24 (11 even n from 4 to 24).

Reproducible exact integer core count and Prüfer comparison:
```js
function C(n,k){if(k<0||k>n)return 0n;let a=1n;for(let i=1;i<=k;i++)a=a*BigInt(n-i+1)/BigInt(i);return a}
function T(n,b){let M=new Map();
 function P(s,r){if(!s)return r===0?1n:0n;if(r<=0)return 0n;let key=s+","+r;if(M.has(key))return M.get(key);
 let z=0n;for(let m=b;m<=s;m+=b)z+=C(s-1,m-1)*BigInt(m)**BigInt(m-1)*P(s-m,r-1);M.set(key,z);return z}
 let z=BigInt(n)**BigInt(n-2);
 for(let r=2;r<=n/b;r++)z+=(-1n)**BigInt(r-1)*BigInt(n)**BigInt(r-2)*P(n,r);return z}
let checks=0,trees=0;
for(let n=2;n<=8;n++){
 let bs=[];for(let b=2;b<=n;b++)if(n%b===0)bs.push(b);let hist=bs.map(()=>0n);
 for(let w=0;w<n**(n-2);w++){
  let p=[],a=w,D=Array(n).fill(1),adj=Array.from({length:n},()=>[]);
  for(let j=0;j<n-2;j++){let x=a%n;a=Math.floor(a/n);p.push(x);D[x]++}
  for(let x of p){let u=D.findIndex(y=>y===1);D[u]=0;D[x]--;adj[u].push(x);adj[x].push(u)}
  let [u,v]=D.map((d,i)=>d===1?i:-1).filter(x=>x>=0);adj[u].push(v);adj[v].push(u);
  let sizes=[];function dfs(i,par){let s=1;for(let j of adj[i])if(j!==par)s+=dfs(j,i);if(par>=0)sizes.push(s);return s}
  dfs(0,-1);for(let i=0;i<bs.length;i++)if(sizes.every(x=>x%bs[i]))hist[i]++;trees++;
 }
 for(let i=0;i<bs.length;i++){if(hist[i]!==T(n,bs[i]))throw Error([n,bs[i]]);checks++}
}
console.log(checks,trees); // 12, 280392
```

Generating-function check, using C from the previous block:
```js
const N=24,zero=()=>Array(N+1).fill(0n);
const mul=(a,b)=>{let s=zero();for(let i=0;i<=N;i++)if(a[i])for(let j=0;j+i<=N;j++)if(b[j])s[i+j]+=a[i]*b[j];return s};
const power=(a,d)=>{let v=zero();v[0]=1n;for(let i=0;i<d;i++)v=mul(v,a);return v};
const Sub=(a,l)=>{let b=zero();for(let i=0;i*l<=N;i++)b[i*l]=a[i];return b};
function phi(n){let c=0;function gcd(a,b){return b?gcd(b,a%b):a}for(let i=1;i<=n;i++)if(gcd(i,n)===1)c++;return c}
function count(q){
 let a=zero();for(let i=0;i<N;i++){let b=zero();for(let h=0;h<=q;h++){let f=power(a,2*h),w=C(q+h,2*h);for(let j=0;j<N;j++)b[j+1]+=w*f[j]}a=b}
 let root=zero();for(let h=0;h<=q;h++){
  let d=2*h+1,L=q-h,tmp=zero();for(let l=1;l<=d;l++)if(d%l===0&&L%l===0){
   let f=power(Sub(a,l),d/l),w=BigInt(phi(l))*C(L/l+d/l-1,d/l-1);for(let j=0;j<N;j++)tmp[j]+=w*f[j]}
  for(let j=0;j<N;j++){if(tmp[j]%BigInt(d))throw Error("root");root[j+1]+=tmp[j]/BigInt(d)}
 }
 let A2=power(a,2),B2=Sub(a,2),u=zero();for(let i=0;i<=N;i++){let v=B2[i]-A2[i];if(v%2n)throw Error("edge");u[i]=root[i]+v/2n}return u
}
const cat=m=>C(2*m,m)/BigInt(m+1);let u=count(1),checks2=0;
for(let n=4;n<=N;n+=2){let L=n/2+1;let v=6n*cat(L-2);if(L%2===0)v+=3n*BigInt(L)*cat(L/2-1);if(L%3===0)v+=4n*BigInt(L)*cat(L/3-1);
 if(v!==6n*BigInt(L)*u[n])throw Error([n,String(v),String(u[n])]);checks2++}
console.log(checks2); // 11
for(let q=1;q<=4;q++){let u=count(q);console.log(q,Array.from({length:8},(_,i)=>u[2*i+2].toString()))}
```

## Decisive archive splices

- [October Paley face-cyclic triangulations and the Camion/Busch gaps](https://github.com/eliottcassidy2000/math/blob/af093952a4685dd06362b8536a220ceb92c7cc20/05-knowledge/results/camion_busch_gaps_polyhedra_collatz_20261002.md) differentiates actual dual/medial geometry and rotation classes from Hamilton counts. Here the dual is an actual polygonal dissection and Burnside gives the exact Catalan quotient; do not equate surface Paley triangulations with genus-zero Keller passports.
- [March Eisenstein norm at 3 and 5](https://github.com/eliottcassidy2000/math/blob/50af0ab0d93cfa406e001b8a82a7505dc54f6e4e/05-knowledge/results/eisenstein_splitting_s116m.out) notes the exact arithmetic identities Phi_6(3)=7, Phi_6(5)=21. The new concrete 3→5 operation introduces one pentagonal face and a corner mark on every triangular face, leading to exactly 1+6=7 classes at n=6, b=2, a=5. Shared number and a literal face-degree transition, not equivalence to the Chan–Pak gaps or Fermat primes; no speculative splitting claims from the old output are used.
- [October prescribed black core and native-move slab](https://github.com/eliottcassidy2000/math/blob/933acccbf6d585d1077526f6eebe72df2109dc18/01-canon/theorems/THM-4819-regular-tournaments-under-native-moves-the-transitive-slab-exact-distance-and-the-prescribed-black-core.md) distinguishes a scalar score constraint from the actual realizable marked core. Here the exact eligible core is a branch-size cut predicate, and the integer no-carry condition controls every weighted white node. Retaining n and gcd alone gives a count coefficient but not a core's individual marks.

The next question is not to infer simultaneous grades from the count. It is to study intersections of the actual single-grade dessin fibers, especially whether different leaf attachments can represent the same R when the white weighted degree changes. The counted finite trees are explicit carriers for that separate test.
