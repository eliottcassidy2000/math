# Three quadrant tents repair the physical fold octagon over Z in every degree

Use [the actual eight-sector fan](https://github.com/eliottcassidy2000/math/blob/db625087a014746f8efd5ec39414ed6b093d80f3/research/gilbreath_physical_eight_sector_linear_gluing_defect_20261214.md), [Hadamard's rational three-tent repair](https://github.com/eliottcassidy2000/math/blob/ef1b008d2972cbf63e20331d180ae52f400f15a6/research/gilbreath_physical_octagon_three_tent_minimal_rational_repair_20261214.md), and the [integral quadratic calculation](https://github.com/eliottcassidy2000/math/blob/2974333f60132e722d07887e9492c7bf4d66d511/research/gilbreath_physical_octagon_integral_quadratic_defect_20261214.md).

**Theorem.** Keep the independently named eight feasible chambers of the physical depth-two absolute-difference circuit. Adjoin any three of the four quadrant tents to both inner magnitudes and the apex. With diagonal input variables and **only** the divided read at 2, these generate over the integers the entire repaired facet-compatible algebra in every degree. No additional higher prime is needed in this example. This is the actual octagon, not the four-apex partition or a formal independent cube. The ordinary three-output algebra alone still has its free linear gap. The result does not assert that deeper chamber fans have the same repair or bound integer wall heights.

## 1. The edgewise algebra is a module generated in degrees at most four

Center at the middle input, writing u=x_0-x_1, v=x_2-x_1, c=x_1. In the transverse ring R_0=Z[u,v], the three ordinary lines u=0, v=0, u-v=0 have repaired ideals J_l=(2l,l²). For the AP line s=u+v=0 the actual two-apex difference is +/-2s, with multiset products differing by \((1+uT)^2(1+vT)^2-1\) after common translation. Therefore its ideal is
\[
J_+=(2s,s^2+2u^2,u^4)
\]
in coordinates s,u. Indeed the coefficients give 2s, s²-2u² modulo 2s, the redundant cubic, and u²(s-u)². The second coefficient implies 4u² modulo 2s, so either sign of 2u² gives the same ideal; the quartic reduces to a unit multiple of u⁴. These ideals are unchanged on adjoining c: translating all entries by c just makes the invertible series substitution T -> T/(1+cT) after a common unit. Thus the full edgewise module is E_0[c].

In cyclic jump coordinates E_0 consists of a free base polynomial and a return-zero tuple of jumps on the eight rays. Each wall ideal occurs twice. Splitting its two jumps into the first and their sum gives four unrestricted copies of the wall ideals, plus the kernel K of the sum map from the four wall ideals to their sum. That sum is the **monomial** ideal
\[
(2u,2v,u^2,v^2).
\]
The four generators already occur on the axes, and all other wall generators belong to that ideal. Present the four wall ideals with their homogeneous generators in degrees at most four. In the resulting free module onto the sum ideal, use those four axis generators as distinguished columns. Every other column can be eliminated by subtracting a homogeneous combination of the distinguished columns of the same degree. The remaining relations on the distinguished columns are the usual pairwise monomial lcm syzygies, now taking lcms both of the integer coefficients and the variable monomials. For completeness, at each monomial grade a coefficient-1 column (if available) eliminates the others, and if there is no coefficient-1 column then all active coefficients are 2 and their ordinary differences generate the kernel. Thus these pairwise syzygies generate integrally, and their total variable degrees are at most four. Projecting the free-module kernel onto K proves the same degree bound for K, hence for E_0.

## 2. Four small Smith tests suffice

For the ordinary edge J_l the degree-d basis in coordinates (l,r) is \(2l r^{d-1}\), followed by \(l^a r^{d-a}\) for 2<=a<=d. For J_+ reduce by the monic generator \(s^2+2u^2\); the residues with s-degree at most one have generators \(2s,4u^2,u^4\). This remainder condition is exact: reducing multiples of 2s produces 4u², and multiples of u⁴ remain in the same remainder span. These give the integral jump lattice used below. The return map has rational rank d+1 for each d>=1 (the two axes already span the full degree-d space over Q), so E_0 has rank 8,18,26,34 in degrees 1,2,3,4. It sits saturated inside the base-plus-jumps lattice because the return condition is a vector equation over Z.

In those four degrees, products of the three-tent generator list and the divided read at 2 have **only unit Smith factors**, with exactly those ranks. Thus they fill E_0 in every generating degree. The Smith replay below computes 8,35,100,249 distinct generated columns, respectively. The fourth tent is A+B-C minus the other three, so all three-tent choices give the same algebra.

For the named-input lifts, reduction modulo c commutes with the divided read at 2: the centered variables become independent inputs with coordinate-square lift when c=0. Thus the full generated algebra surjects onto E_0 modulo c. It contains the diagonal c, and a homogeneous induction after subtracting a lift and dividing the remainder by c in E_0[c] proves equality over Z in all degrees. No higher-degree experiment is used in that step.

## Replay

```js
function smith(cols){
 const A=Array.from({length:cols[0].length},(_,i)=>cols.map(col=>BigInt(col[i]))),m=A.length,n=cols.length,d=[];
 const R=(i,j)=>{[A[i],A[j]]=[A[j],A[i]]},C=(i,j)=>{for(const row of A)[row[i],row[j]]=[row[j],row[i]]};
 for(let k=0;k<Math.min(m,n);k++){
 let pick=null;for(let i=k;i<m&&!pick;i++)for(let j=k;j<n;j++)if(A[i][j]){pick=[i,j];break}
 if(!pick)break;R(k,pick[0]);C(k,pick[1]);
 for(;;){
  let go=false;
  for(let i=k+1;i<m;i++)if(A[i][k]){let q=A[i][k]/A[k][k];for(let j=k;j<n;j++)A[i][j]-=q*A[k][j];if(A[i][k])R(i,k);go=true;break;}
  if(go)continue;
  for(let j=k+1;j<n;j++)if(A[k][j]){let q=A[k][j]/A[k][k];for(let i=k;i<m;i++)A[i][j]-=q*A[i][k];if(A[k][j])C(j,k);go=true;break;}
  if(go)continue;
  for(let i=k+1;i<m&&!go;i++)for(let j=k+1;j<n;j++)if(A[i][j]%A[k][k]){for(let a=k;a<n;a++)A[k][a]+=A[i][a];go=true;break}
  if(!go)break;
 }
 d.push(Number(A[k][k]<0n?-A[k][k]:A[k][k]));
 }
 return d;
}
const result=(()=>{

const choose=(n,k)=>{let v=1;for(let i=1;i<=k;i++)v=v*(n+1-i)/i;return v};
const S=[[2,1],[1,2],[-1,2],[-2,1],[-2,-1],[-1,-2],[1,-2],[2,-1]],kind=["v","minus","u","plus","v","minus","u","plus"];
const add=(a,b)=>a.map((x,i)=>x+b[i]),diff=(a,b)=>a.map((x,i)=>x-b[i]),scale=(a,k)=>a.map(x=>x*k);
function prod(a,b){let r=new Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)r[i+j]+=a[i]*b[j];return r}
function power(a,p){let b=[1];while(p--)b=prod(b,a);return b}
function del(a,p){let s=Array.from({length:(a.length-1)*p+1},(_,i)=>i%p?0:a[i/p]);return scale(diff(s,power(a,p)),1/p)}
const T=S.map(([u,v],i)=>{
 const a=[0,Math.sign(u)],b=[Math.sign(v),0],c=scale(diff(a,b),Math.sign(Math.abs(u)-Math.abs(v)));
 return [[0,1],[1,0],a,b,c,...[0,1,2].map(k=>(i>>1)===k?diff(add(a,b),c):[0,0])];
});
const cols=[[],T[0].map((_,i)=>T.map(t=>t[i]))];
function uniq(data){const M=new Map;for(const c of data)M.set(c.flat().join(","),c);return [...M.values()]}
function coord(f,k){
 const d=f.length-1;
 const z=k==="u"?f.slice():k==="v"?f.slice().reverse():Array.from({length:d+1},(_,a)=>f.reduce((q,v,i)=>{
  if(k==="minus")return q+(a<=i?v*choose(i,a):0);
  return q+(a<=d-i?v*choose(d-i,a)*(-1)**(d-i-a):0);
 },0));
 if(k!=="plus"){
  if(z[0]!==0||z[1]%2)throw Error([z,k]);
  return [z[1]/2,...z.slice(2)];
 }
 const out=[];for(let a=d;a>=2;a--){out.push(z[a]);z[a-2]-=2*z[a];}
 if(z[1]%2||z[0]%(d<2?1:d<4?4:1)||d<2&&z[0]!==0)throw Error([z,k]);
 out.push(z[1]/2);if(d>=2)out.push(z[0]/(d<4?4:1));
 return out;
}
const build=O=>O.map(o=>[...o[0],...kind.flatMap((k,i)=>coord(diff(o[i],o[(i+7)%8]),k))]);
const output=[];
for(let d=1;d<=4;d++){
 if(d>1){
  let C=[];for(let i=1;i<=d/2;i++)for(const a of cols[i])for(const b of cols[d-i])C.push(a.map((p,j)=>prod(p,b[j])));
  for(const p of [2])if(d%p===0)for(const a of cols[d/p])C.push(a.map(z=>del(z,p)));
  cols[d]=uniq(C);
 }
 const Q=build(cols[d]),D=smith(Q);
 output.push({d,ng:Q.length,ambient:Q[0].length,rank:D.length,torsion:D.filter(k=>k!==1)});
}
return output;
})();
if(result.map(x=>x.rank).join()!=="8,18,26,34"||result.some(x=>x.torsion.length))throw Error(result);
console.log(result);
```

The result describes integral tuple compatibility after supplying three extra marked outputs. It does not make those outputs available from the unmarked Gilbreath wall, provide a global Frobenius/shtuka construction, or impose an integer-height bound.


## Optimal homogeneous read count once the six linear marks are supplied

Fix the three-tent linear algebra as a starting point. The first added reads must supply at least six independent **quadratic** values, even if arbitrary compatible quadratic functions are allowed. Indeed the ordinary-product gap in transverse degree two is Z² ⊕ Z/4 ⊕ (Z/2)³, whose quotient by 2 has dimension six. Higher-degree reads cannot change that degree. The six named first divided reads attain this minimum. Once transverse degree two is full, ordinary products already fill degree three. After all possible ordinary products of lower degrees, the transverse degree-four gap is (Z/4)², so at least two independent quartic values are still needed even if those values need not come from divided reads. The second divided reads of the two opposite-sign tents supply them. This agrees with [Fermat's quartic replay](https://github.com/eliottcassidy2000/math/blob/2c3a215ed15d5d38321d4b4bee086d66715d93b0/research/fermat_physical_gilbreath_octagon_all_degree_integral_repair_20261214.md), and strengthens a fixed-palette omission check: the bound is on arbitrary added homogeneous values at the named degree. Supplying separate homogeneous components in one nonhomogeneous object does not count as just one value here. By a common-variable reduction, no fewer full-coordinate homogeneous oracle values could suffice either.

Replay variation: choose tent quadrant indices [0,1,3] in the above script to retain the positive-positive tent and the two opposite-sign tents. Insert all first reads only at degree 2. At degree 4 append `cols[1][i].map(z=>del(del(z,2),2))` for i=6,7 individually and together. Starting with neither second read leaves the factors (4,4); either alone leaves (4); both leave no nonunit factors. The ranks are 34 in all four cases.
