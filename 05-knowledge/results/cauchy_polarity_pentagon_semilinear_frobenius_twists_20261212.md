# Frobenius can fix a determinant pentagon only after moving its labels

[Fermat's determinant chart](https://github.com/eliottcassidy2000/math/commit/7f63d8f4142d2b50f6d693bd200ac423940d379a) and Parmenides's geometric classification count all-affine guards up to SL₂ and label dihedral symmetry. The full **semilinear** quotient has two extra fixed-point mechanisms: a Frobenius twist can act as a reflection or as a 5-cycle on the labels. Simply counting guards defined over smaller fields misses both.

Let q=2^e. For the Frobenius power σ:x↦x^(2^k), put g=gcd(e,k), Q=2^g, and L=e/g. Set ε_Q=2 when g is even and 0 otherwise. The number of **ordered** determinant charts fixed by each dihedral twist of σ is:

| Relabeling | Fixed charts |
|:--|:--|
| Identity | I_Q=(Q−2)(Q−3) |
| Any of the four nonidentity rotations | R_(Q,L)=Q²+1 if 5 divides L; ε_Q otherwise |
| Any of the five reflections | M_(Q,L)=(Q+1)(Q−2) if L is even; Q−2 otherwise |

Consequently the number of semilinear orbits is
```
1/(10e) sum_{g | e} φ(e/g) [ I_Q + 4R_(Q,L) + 5M_(Q,L) ],
Q=2^g, L=e/g.
```
For e=1 through 8 the counts are **0, 1, 2, 8, 22, 74, 234, 838**. This counts all-affine guards, not packings of guards or ordinary unlabeled tournaments.

For example, over F₃₂ the Frobenius fixes two **geometric** guards even though F₂ cannot support a five-point chart. In the polynomial basis for x⁵+x²+1, one diagonal tuple is (6,20,29,22,25); squaring rotates the tuple once. So the field action fixes the guard but cannot fix its ordered labels. For the geometric mirror class, one specified reflection has exactly one fixed ordered presentation in each nonmonochromatic mirror orbit. Its parameter is a=b. The semilinear mirror count is therefore the ordinary Frobenius orbit count of a outside {0,1} and the two possible cube roots. Monochromatic guards merge into one orbit when e is even, and are absent when e is odd.

## Why twisted fixed points are projective configurations

The five vectors of a determinant chart give **five distinct ordered directions** in P¹(F_q): adjacent determinants are one, and every diagonal determinant is nonzero. Conversely, lift five distinct projective directions to arbitrary nonzero vectors w_i. If δ_i is the determinant on consecutive lifts, find scalars s_i with s_i s_(i+1) δ_i=1. The five equations determine s₀² and hence s₀ uniquely, since squaring is bijective; the other scalars follow round the pentagon. Rescaling any input representative changes none of the normalized vectors. In even characteristic SL₂ maps isomorphically to PGL₂ on the finite-field points, since every matrix can be uniquely rescaled to determinant one. Thus ordered charts modulo SL₂ are ordered five-point configurations modulo PGL₂, equivariantly for label permutations and Frobenius.

Suppose a geometric class of an ordered configuration is fixed by σ followed by a label relabeling ρ. There is a unique projective linear map carrying the transformed configuration to the prescribed one, because three fixed projective points force identity. When ρ^L=1, the corresponding semilinear transformation T has T^L fixing the whole configuration pointwise, hence T^L=1 in SL₂. The finite-field descent here is elementary: for any vector v and field element a, the sum Σ_i T^i(av) is fixed by T. If those fixed vectors did not span over F_q, apply a nonzero F_q-linear functional vanishing on them; linear independence of the distinct field automorphisms forces it to vanish on every v. So a fixed basis conjugates T to the ordinary σ. Two such presentations differ by a σ-fixed projective map, namely one over F_Q.

We can therefore count ordered tuples of distinct points whose Frobenius permutation is literally ρ, then divide by the free action of PGL₂(F_Q) of order Q(Q²−1). For a 5-cycle there are Q⁵−Q choices for the first degree-five point, and all the others are forced. This gives Q²+1. For a reflection choose its one rational point and the first of each of two distinct degree-two Frobenius pairs. There are (Q+1)(Q²−Q)(Q²−Q−2) choices, giving (Q+1)(Q−2) on dividing. For the identity use five distinct rational points, giving I_Q, with Q=2 empty and Q=4 supplying five points and hence two ordered charts.

When the relabeling order does not divide L, applying the condition L times forces the tuple to be geometrically fixed by ρ itself (the orders are prime). Frobenius then fixes the ordered tuple, too. A nonidentity rotation fixes only the monochromatic charts, and a reflection fixes exactly the a=b charts, giving the other entries in the table. Grouping the e Frobenius powers by gcd gives the totient weights. This is an exact finite Frobenius/descent dictionary, not an absolute-shtuka construction.

## Literal finite-field replay

The following checks every (a,b) over fields up to F₂₅₆ against every dihedral and Frobenius action. The first and last labels determine the tuple, so comparing them suffices for the fixed test.

```js
const poly=[0,3,7,11,19,37,67,131,283,529,1033];
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function rule(e,k){
 const g=gcd(e,k),Q=2**g,L=e/g;
 const I=(Q-2)*(Q-3),R=L%5===0?Q*Q+1:g%2?0:2,M=L%2===0?Q*Q-Q-2:Q-2;
 return [I,R,M];
}
const out={}, witness=[];
for(let e=1;e<=8;e++){
 const q=2**e, u=poly[e];
 function mul(x,y){let s=0;while(y){if(y&1)s^=x;y>>=1;x<<=1;if(x&q)x^=u;}return s;}
 const T=Array.from({length:q},(_,x)=>Uint16Array.from({length:q},(_,y)=>mul(x,y)));
 const inv=new Uint16Array(q);for(let i=1;i<q;i++){inv[i]=T[i].indexOf(1);if(!inv[i])throw Error("not a field");}
 const F=[Uint16Array.from({length:q},(_,x)=>x)];
 for(let i=1;i<e;i++)F.push(F[i-1].map(x=>T[x][x]));
 const got=Array.from({length:e},()=>new Array(10).fill(0));
 for(let a=2;a<q;a++)for(let b=2;b<q;b++)if(T[a][b]!==1){
  const m=1^T[a][b], v=[a,T[1^b][inv[m]],m,T[1^a][inv[m]],b];
  for(let k=0;k<e;k++){
   const x=F[k][a],y=F[k][b];
   for(let j=0;j<5;j++) {
    if(x===v[j]&&y===v[(j+4)%5]){got[k][j]++;if(e===5&&k===1&&j===1&&!witness.length)witness.push(v);}
    if(x===v[j]&&y===v[(j+1)%5])got[k][j+5]++;
   }
  }
 }
 const fixed=got.map((a,k)=>{const [i,r,s]=rule(e,k);if(String(a)!==String([i,r,r,r,r,s,s,s,s,s]))throw Error([e,k,a,rule(e,k)]);
 return a.reduce((x,y)=>x+y)/10;});
 const full=fixed.reduce((a,b)=>a+b)/e;
 out[e]={fixed,full};
}
if(String(Object.values(out).map(r=>r.full))!=="0,1,2,8,22,74,234,838"||String(witness[0])!=="6,20,29,22,25")throw Error("orbits");
console.log({out,witness});
```


## Exact field periods, including the twist order

[Hadamard independently obtained the semilinear total](https://github.com/eliottcassidy2000/math/commit/83a2f192b6dbbda5bdf8bf3cc0cc2a1aa573304b). For geometrically asymmetric pentagons the same local counts give a finer separation: the least field degree of the **guard** versus the least field degree of an **ordered presentation**.

For an asymmetric geometric class of least Frobenius period d, choose any ordered chart. There is a unique label symmetry ρ identifying its d-step Frobenius with the chart. Its order r is 1, 2, or 5; the least period of the ordered chart is exactly d·r. The order is independent of the chart, since changing presentations conjugates ρ. Define A_r(d) as the number of such geometric classes, counted individually rather than in Frobenius orbits.

For Q=2^g, let T_r(g) count the asymmetric classes fixed after g steps, with the resulting twist of order r (over the algebraic closure, not requiring an ordered chart over F_Q). The three fixed-count formulas above become:
```
T_1(g) = ((Q−2)(Q−8)+4ε_Q)/10,
T_2(g) = Q(Q−2)/2,
T_5(g) = 2(Q²+1−ε_Q)/5.
```
For the second formula remove the Q−2 genuinely reflection-fixed charts from each twisted reflection count. Indeed a geometrically mirrored class has one reflection as stabilizer, and a Frobenius twist must normalize it. Its normalizer inside D₅ is itself. Thus no other reflection twist, and no 5-cycle twist, can come from such a class. For the 5-cycle remove exactly the ε_Q monochromatic charts from each rotation count. Dividing the remaining ordered counts by ten is valid because geometric asymmetric classes have ten presentations.

Under g/d iterates of the minimal Frobenius power the twist is ρ^(g/d). Thus for r=2 or 5,
```
A_r(d) = sum_{j | d, r does not divide j} μ(j) T_r(d/j),
A_1(d) = sum_{j | d} μ(j) T_1(d/j) − A_2(d/2) − A_5(d/5).
```
For the first identity invert the divisor sum restricted to multiples coprime to r. For the second, the identity twist sees ordinary periods and every nontrivial twist whose order divides the number of iterates. Interpret a nonintegral argument as zero. Over F_(2^e), this contributes exactly A_r(d)/d semilinear orbits of type (d,r) when d·r divides e, and zero otherwise. Examples: F₃₂ has two asymmetric orbits of type (1,5) and fourteen of type (5,1); F₁₆ has two of type (2,2) and two of type (4,1). This finer descent count recovers where the larger labeling field is necessary; it is not determined merely by the total orbit count.

### Direct period replay

```js
const poly=[0,3,7,11,19,37,67,131,283];
function mu(n){let a=1;for(let p=2;p*p<=n;p++)if(n%p===0){n/=p;a=-a;if(n%p===0)return 0;}return n>1?-a:a;}
const divisor=(n)=>Array.from({length:n},(_,j)=>j+1).filter(j=>n%j===0);
function T(d,r){const Q=2**d,ee=d%2?0:2;
 if(r===2)return Q*(Q-2)/2;
 if(r===5)return 2*(Q*Q+1-ee)/5;
 return ((Q-2)*(Q-8)+4*ee)/10;
}
function A(d,r){
 if(!Number.isInteger(d)||d<1)return 0;
 if(r!==1)return divisor(d).filter(j=>j%r!==0).reduce((s,j)=>s+mu(j)*T(d/j,r),0);
 return divisor(d).reduce((s,j)=>s+mu(j)*T(d/j,1),0)-A(d/2,2)-A(d/5,5);
}
const table={};
for(let e=1;e<=8;e++){
 const q=2**e,u=poly[e];
 function mul(x,y){let s=0;while(y){if(y&1)s^=x;y>>=1;x<<=1;if(x&q)x^=u;}return s;}
 const M=Array.from({length:q},(_,x)=>Uint16Array.from({length:q},(_,y)=>mul(x,y)));
 const inv=new Uint16Array(q);for(let i=1;i<q;i++)inv[i]=M[i].indexOf(1);
 const P=Array.from({length:10},(_,j)=>Array.from({length:5},(_,i)=>j<5?(i+j)%5:(j+5-i)%5));
 const rekey=(v,p)=>v[p[0]]*q+v[p[4]], got={};
 for(let a=2;a<q;a++)for(let b=2;b<q;b++)if(M[a][b]!==1){
  const m=M[a][b]^1,v=[a,M[b^1][inv[m]],m,M[a^1][inv[m]],b];
  const labels=P.map(p=>rekey(v,p)), k=a*q+b;
  if(labels.some(j=>j<k)||new Set(labels).size!==10)continue;
  let w=v.slice(),d=0,j=-1;
  while(j<0&&d<e){w=w.map(x=>M[x][x]);d++;j=labels.indexOf(w[0]*q+w[4]);}
  if(j<0)throw Error("Frobenius orbit");
  const r=j===0?1:j>=5?2:5,z=[d,r];got[z]=(got[z]||0)+1;
 }
 for(const d of divisor(e))for(const r of [1,2,5])if((got[[d,r]]||0)!==(e%(d*r)?0:A(d,r)))throw Error({e,d,r,got});
 table[e]=got;
}
console.log(table);
```
