# Registered spectral fibers at a prime dividing the board size

The [tied Pfaffian seam](https://github.com/eliottcassidy2000/math/commit/5f6f99932d484d6329027a9b97b209074e57a5b4) exposes the characteristic polynomial of a matrix after a marked registration. Over characteristic prime to the board size one can split the constant direction from the zero-sum space. **At a prime dividing the size, that splitting fails. On the unit-total stratum the fiber is instead exactly a unipotent orbit, and this classification lifts through every local precision, including characteristic two.**

Let R be a field of characteristic p or a quotient of a discrete valuation ring with residue characteristic p. Let p divide n. Write e for the all-ones column, w=eᵀ, J=ew, ν=n·1_R. Let A be an n by n matrix over R and suppose σ=wAe is a unit. For each permutation P observe the characteristic polynomial of AP. For another matrix B the following are equivalent:

1. all registered characteristic polynomials agree;
2. just the first two nonleading coefficients agree at the anchor bank described below;
3. for a unique t in R, B=(I+tJ)^−1 A (I+tJ).

Since ν is in the maximal ideal, all the matrices I+tJ are invertible. Their product parameter is t+u+νtu. Over a finite R the fiber has exactly |R| members. Over a residue field ν=0 and J²=0, so these are genuine unipotent conjugacies. The good-characteristic constant/zero-sum calculation is consistent with this result but cannot be used at p|n.

## The integral anchor bank

Take the identity, all transpositions, and one orientation of each 3-cycle (i,j,n) through the anchor n. There are 1+(n−1)² registrations. The differences P−I for the nonidentity members form a basis of the zero-row/zero-column-sum matrices over the integers, hence over every R. Use their upper-left (n−1) square as coordinates. The swap (i,n) gives −E_ii; (i,j) away from the anchor gives E_ij+E_ji−E_ii−E_jj; and the oriented cycle gives E_ij−E_ii−E_jj. These yield all matrix units with integral coefficients. Thus knowing an affine-linear function of P on the bank determines it on all permutations. This bank is minimal for arbitrary affine-linear functions on their affine span, not necessarily for arbitrary nonlinear observation protocols.

## Proof over the residue field

The first coefficients imply tr((B−A)P)=0 everywhere. Orthogonality to zero-margin matrices means B−A=u w+e v for a column u and a row v; evaluate against each four-corner contrast to see this. The identity registration gives w u=α and v e=−α.

Use e₂, the second elementary coefficient, **without dividing by two**. For any P the difference in second coefficients equals the negative of
```
(wA)P u + vP(Ae) + ν·vP u + α².
```
Indeed the update is u w+e vP with trace zero; its e₂ is the determinant of its two-by-two compression, −α²−νvPu. The cross term with AP is −tr(AP(u w+e vP)). The expression is affine-linear in P, so the anchor bank suffices for this equality too.

In the field ν=0. Write c=Ae and r=wA, and reduce the outer-product relation from the P differences modulo constant columns and rows. It is
```
bar(u) bar(r) + bar(c) bar(v) = 0.
```
The row w and column e pair with these quotients because we=0. Applying them gives bar(u)=t bar(c) and bar(v)=−t bar(r), with t=α/σ. Thus B−A=t(AJ−JA)+hJ. The second equality at the identity gives hσ+t²σ²=0. Since J²=0 and JAJ=σJ, this is exactly conjugation by I+tJ in the stated direction. Conversely these conjugacies commute with every registration, so preserve the entire bank.

## Lift one digit without a split constant line

Suppose the two matrices have been made equal modulo the k-th power of the uniformizer, k≥1, by such a conjugacy. Divide their difference by that power and compare the next digit. The first equality above still gives the row-plus-column form. In the second equality the quadratic terms in the update disappear, so the same quotient argument now gives precisely t(AJ−JA), with no scalar J term. Conjugating by I+π^k tJ corrects that digit. Start with the field calculation and iterate. Products of these corrections stay in the same family I+tJ. Finally
```
B e−A e = t(ν A e−σ e).
```
Every coordinate multiplying t is a unit, since it reduces to −σ, proving uniqueness and giving a direct calibrated open read. No recovery across places without chosen integral frames is asserted.

The [ramified trace continuation state](https://github.com/eliottcassidy2000/math/commit/431d186221c8f1f0dd3d6e06fa18dfeaf40361d5) suggested correcting one digit before comparing the next. The relevant obstruction here is different: it is the nonsplit constant line, not the different ideal. The [integral registered seam atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/959a7f203fddbccd3f4333c003067ae9bc87677e) provides the distinction between an integral contrast basis and a Fourier coordinate split.

## Binary consequence and exact replay

Modulo two, for even n and odd total number of ones, the fibers of the entire registered spectral bank are precisely two-element pairs
```
A  ↔  A + AJ + JA + J.
```
The relation is genuinely modular. For n=4, E₁₁ is paired with the all-ones principal three-by-three block on labels 2,3,4; their integer traces are 1 and 3. This does not identify their integer Pfaffian readouts. The exhaustive replay below checks complete unit-total fibers for n=2 modulo 2,4,8, n=3 modulo 3, and n=4 modulo 2, using only the two coefficients at the anchor bank to declare equality.

```js
const mod=(x,q)=>(x%q+q)%q;
function perms(n){if(!n)return [[]];return perms(n-1).flatMap(p=>Array.from({length:n},(_,i)=>[...p.slice(0,i),n-1,...p.slice(i)]));}
function star(n){const I=Array.from({length:n},(_,i)=>i),a=[I];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){const p=I.slice();[p[i],p[j]]=[p[j],p[i]];a.push(p);}
for(let i=0;i<n-1;i++)for(let j=i+1;j<n-1;j++){const p=I.slice();p[i]=j;p[j]=n-1;p[n-1]=i;a.push(p);}return a;}
function key(A,q,P){const n=A.length;return P.map(p=>{let a=0,b=0;
for(let i=0;i<n;i++){a+=A[i][p[i]];for(let j=i+1;j<n;j++)b+=A[i][p[i]]*A[j][p[j]]-A[i][p[j]]*A[j][p[i]];}
return [mod(a,q),mod(b,q)].join(",");}).join(";");}
function gauge(A,q,t){const n=A.length,d=A.map(r=>r.reduce((s,x)=>s+x,0)),f=A[0].map((_,j)=>A.reduce((s,r)=>s+r[j],0)),sig=d.reduce((s,x)=>s+x,0);
 let inv=0;for(let a=0;a<q;a++)if(mod(a*(1+n*t),q)===1){inv=a;break;}
 if(!inv)throw Error("not a unit");return A.map((r,i)=>r.map((u,j)=>mod(u+t*d[i]-t*inv*f[j]-t*t*sig*inv,q)));
}
function det(A){if(!A.length)return 1;return A[0].reduce((s,v,i)=>s+(i%2?-1:1)*v*det(A.slice(1).map(r=>r.filter((_,j)=>j!==i))),0);}
function check(n,q,p){const S=star(n),P=perms(n),B=new Map();let boards=0;
 for(let mask=0;mask<q**(n*n);mask++){
  let h=mask,sum=0;const A=Array.from({length:n},()=>Array.from({length:n},()=>{const v=h%q;h=(h-v)/q;sum+=v;return v;}));
  if(sum%p===0)continue;boards++;
  const k=key(A,q,S),b=B.get(k);if(b){b.size++;continue;}
  const kp=key(A,q,P),ss=new Set;
  for(let t=0;t<q;t++){
   const g=gauge(A,q,t);ss.add(JSON.stringify(g));
   if(key(g,q,P)!==kp)throw Error("invariance");
  }
  if(ss.size!==q)throw Error("not free");
  B.set(k,{size:1});
 }
 for(const {size} of B.values())if(size!==q)throw Error("fiber size "+size);
 return [n,q,S.length,boards,B.size];
}
const I=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>!i&&!j?1:0));
const I2=gauge(I,2,1),n=4;
if(I2.flat().reduce((s,x)=>s+x,0)!==9||
   I2.reduce((s,r,i)=>s+r[i],0)!==3)throw Error("integral alias");
const out=[[2,2,2],[2,4,2],[2,8,2],[3,3,3],[4,2,2]].map(x=>check(...x));

if(JSON.stringify(out)!=="[[2,2,2,8,4],[2,4,2,128,32],[2,8,2,2048,256],[3,3,5,13122,4374],[4,2,10,32768,16384]]")throw Error(out);
console.log(out);
```
