# Complete registered-spectral fibers over a size-dividing residue field

The [unit-total theorem](https://github.com/eliottcassidy2000/math/commit/25436e7d06c7a7c303b09f44d2d5f38af7b5f7a4) classifies the case in which the entry sum is a unit and the residue characteristic divides n. Here is the complete classification over the residue field, including the zero-total strata. A third coefficient is genuinely necessary in one of them.

Let K be a field of characteristic p with p|n. Write e=1, w=eᵀ, J=ew, c=Ae, r=wA, σ=wAe. Compare the family of characteristic polynomials of AP over permutation registrations P, with labels fixed. Row or column margins are called constant when c or r is a multiple of e or w. The full fiber is:

| Stratum | Exact fiber over K | Size over F_q |
|---|---|---:|
| σ≠0 | (I+tJ)^−1 A (I+tJ) | q |
| σ=0, both margins nonconstant | (I+tJ)^−1 A (I+tJ) | q |
| σ=0, only column-sum margin r is constant | A+u w, with wu=0 | q^(n−1) |
| σ=0, only row-sum margin c is constant | A+e v, with ve=0 | q^(n−1) |
| c=μe, r=λw | A+uw+ev, wu=α=−ve, α∈{0,μ−λ} | (1 if μ=λ, else 2)·q^(2n−3) |

The **first three** nonleading coefficients on the integral anchor bank (identity, transpositions, and anchored oriented 3-cycles) suffice in every stratum. The first two already suffice except at zero total with both margins nonconstant; there they leave an additional scalar J direction.

## First and second coefficients

Use the first trace and the anchor basis to write Δ=B−A=u w+e v with wu=α=−ve. As n=0 in K, the second-coefficient difference is the negative of
```
r P u + v P c + α² .
```
Its linear part vanishes on registration differences precisely when
```
bar(u) bar(r) + bar(c) bar(v) = 0
```
after quotienting columns by Ke and rows by Kw. These equations hold in characteristic two because e₂ was used directly rather than trace squared divided by two. The unit-total case is the cited theorem.

At zero total, if both margin classes are nonzero the outer-product equation gives bar(u)=t bar(c) and bar(v)=−t bar(r). Here α=0, so the identity second coefficient imposes no condition on the scalar h in Δ=t(AJ−JA)+hJ. Conjugating away the t term, which is exact because J²=JAJ=0, leaves a rank-one difference hJ. Its characteristic-polynomial effect is
```
−h w adj(λI−AP)e.
```
Both initial terms vanish because we=wAe=0. The first possible one, at λ^(n−3), is −h rPc. Since both margin classes are nonzero, the functional P↦rPc cannot vanish at every point of the anchor bank (its four-corner contrasts give the outer product of the two margin classes). Hence the third coefficient forces h=0. For any h≠0 the first two really do fail to detect A+hJ.

If just r is constant, the outer-product equation forces v constant. Absorb ev into uw, retaining wu=0. Now wAP=λw and w(λ' I−AP)^−1u=0 as a rational function of λ', so every such rank-one change preserves the full bank. Transpose the argument if just c is constant.

If both are constant, AP preserves the flag Ke⊂ker w⊂Kⁿ. Its scalars at the ends are μ and λ. The middle quotient is unchanged by every row-plus-column update, since the update maps ker w into Ke. The scalars after the update are μ−α and λ+α. Their sum is unchanged and their product is unchanged exactly when α=0 or μ−λ, as tested by the second coefficient. Each given α allows two affine spaces of dimension n−1 for u,v, and the one-dimensional common gauge (u,v)↦(u+t e,v−t w) subtracts one dimension. This proves the table.

## A nonunit lift that is still rigid

Over a finite precision quotient of a DVR, suppose both margins are nonconstant **after reduction**, even if σ is not a unit. The same unipotent family from the unit-total case, interpreted as C(t)=I+tJ with n in the maximal ideal, is the complete fiber. The first three coefficients suffice. Indeed the field classification starts the induction; for a discrepancy at the next uniformizer digit, use the linearization of the two leading coefficients to express it as t(AJ−JA)+hJ modulo the residue field. A conjugation by C(π^j t) removes the t part at digit j, for j≥1. The linear third coefficient then kills h by the same rPc read. Uniqueness follows already from one row difference in a single column, since
```
(B_ij−A_ij)−(B_kj−A_kj) = t(c_i−c_k)
```
and some c_i−c_k is a unit. This does not classify the thickened fibers where either margin becomes constant in the residue field.

## Replay

At order four over F₂ the zero-total, two-nonconstant-margin stratum has 4,608 two-coefficient fibers of size four, and 9,216 three-coefficient fibers of size two. This is an exact distinction from the binary integer-spectrum classification in [the split-characteristic study](https://github.com/eliottcassidy2000/math/commit/a3f6c2cab7bbb15b630561ac4ac1b795e567ab0e): the arithmetic is in the residue field, not over the integers. The loop below also checks the full field fiber sizes at order two over F₂ and order three over F₃.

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
}function fullkey(A,q,P,k){const n=A.length,out=[];
for(const p of P){let a=0,b=0,c=0;for(let i=0;i<n;i++){a+=A[i][p[i]];for(let j=i+1;j<n;j++){
 b+=A[i][p[i]]*A[j][p[j]]-A[i][p[j]]*A[j][p[i]];
 for(let l=j+1;l<n;l++)c+=det([i,j,l].map(v=>[p[i],p[j],p[l]].map(w=>A[v][w])));
 }}
 out.push([mod(a,q),mod(b,q),k===3?mod(c,q):0].join(","));
}return out.join(";");}
function field(n,q,k){
 const count={},S=star(n),B=new Map();
 for(let i=0;i<q**(n*n);i++){
  let x=i;const A=Array.from({length:n},()=>Array.from({length:n},()=>{const d=x%q;x=(x-d)/q;return d;}));
  const c=A.map(r=>mod(r.reduce((s,v)=>s+v,0),q)),r=c.map((_,j)=>mod(A.reduce((s,w)=>s+w[j],0),q)),sig=mod(c.reduce((s,a)=>s+a,0),q);
  const rc=new Set(r).size===1,cc=new Set(c).size===1;
  const [tag,want]=sig?["unit",q]:!rc&&!cc?["mixed-margins",q**(k===3?1:2)]:rc!==cc?["one-constant",q**(n-1)]:r[0]===c[0]?["equal-constants",q**(2*n-3)]:["unequal-constants",2*q**(2*n-3)];
  const key=fullkey(A,q,S,k);const b=B.get(key);if(b){if(b.want!==want||b.tag!==tag)throw Error("changed strata");b.sz++;}else B.set(key,{tag,want,sz:1});
 }
 for(const {tag,want,sz} of B.values()){if(want!==sz)throw Error([tag,want,sz]);count[tag]=(count[tag]||0)+1;}
 return count;
}
const all=[field(2,2,3),field(3,3,3),field(4,2,3),field(4,2,2)];

if(JSON.stringify(all)!=="[{"equal-constants":2,"unit":4,"unequal-constants":1},{"equal-constants":9,"unit":4374,"one-constant":324,"unequal-constants":9,"mixed-margins":972},{"equal-constants":32,"unit":16384,"one-constant":1536,"unequal-constants":16,"mixed-margins":9216},{"equal-constants":32,"unit":16384,"one-constant":1536,"unequal-constants":16,"mixed-margins":4608}]")throw Error(all);
console.log(all);
```
