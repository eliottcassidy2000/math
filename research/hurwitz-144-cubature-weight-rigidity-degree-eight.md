# On the 144 Hurwitz-shell sites, degree eight already forces the degree-eleven rule

The [24+24+96 construction](https://github.com/eliottcassidy2000/numerology/blob/022ad4ab437d75cf945bb47a8c64c8cda46ce3ae/24/hurwitz-two-24-cells-plus-96-degree-eleven-sharp-carrier.md) fixes the weights after averaging over symmetry. The individual weights are in fact forced **without** averaging. On those same 144 sites, any signed rule exact through degree eight is already the published degree-eleven rule, with all 144 weights positive. At degree seven there are exactly three degrees of freedom; the smallest positive support has 48 sites, and the next possible support has 64. All claims are for this fixed carrier.

## Which weights can vary

Choose one representative per antipodal line, using the integer vectors specified in the construction. Let A be the 12 short lines, B the 12 long lines, C the 48 added lines. Divide A into three groups A₀,A₁,A₂ of four lines: axes, negative half-sign product, positive half-sign product. Divide C into C₀,C₁,C₂ of sixteen lines: supports of size three, positive product of the signs of the (3,1,1,1) type, and negative product of those signs. All antisymmetric weights are already forced to vanish at degree seven: the degree-seven homogeneous monomial matrix on the lines has full rank 72; normalizing an odd monomial evaluation just rescales each column by a nonzero real number. Thus each directed weight equals half the line weight even if antipodality was not assumed.

The degree-six homogeneous even matrix has rank 69. A kernel basis, multiplied by 27, consists of the following three vectors indexed by i=0,1,2:
- on Aⱼ, the constant 36[i=j]−32;
- on B, the constant −16;
- on Cⱼ, the constant 27[i=j].

The exact null identities follow from integer monomial evaluations after multiplying by 1728, which clears all norm cubed denominators. A modular rank lower bound of 69 proves there are no other kernel directions. On S³ every lower even degree can be homogenized to degree six by powers of the squared radius. The degree-eight matrix instead has rank 72, so it leaves no even freedom. These three lower bounds use Gaussian elimination modulo 101 on the integer representative matrices, hence are valid over the rationals and the reals. A known positive solution at degree eleven supplies existence.

## Complete nonnegative degree-seven family

Start with line weight 1/24 on each A and B line and zero on C, the exact [two-shell degree-seven rule](https://github.com/eliottcassidy2000/numerology/blob/234a43448863fc23d2b70e729bbc5192101a626d/24/hurwitz-24-dual-shell-unique-spherical-seven-cubature.md). Let t_i be the line weight on Cᵢ and S=Σt_i. All degree-seven rules have

    A_i : 1/24 + (36t_i−32S)/27     B : 1/24−16S/27     C_i : t_i.

For nonnegative weights t_i≥max(0,(32S−9/8)/36). Summing these inequalities gives S≤9/160, so B stays strictly positive. The feasible region is two tetrahedra sharing the triangle S=9/256: one apex is the origin; the other is (3/160,3/160,3/160). The three shared vertices are permutations of (9/256,0,0). If S=0 the only rule has 48 sites. For 0<S<9/256 all 48 original sites remain and at least 32 new sites enter. At S=9/256 with only one positive coordinate precisely two A groups vanish, giving 64 sites; with more positives the support is larger. For S>9/256 all 96 C sites and all 24 B sites are present. In particular 48 is sharp and unique, and 64 is the sharp next size.

The Mondrian analogy is limited but useful: averaging can show that a symmetric formula works without establishing that its individual entries are forced. Here three genuine weight exchanges disappear at the next even degree; that is a rank statement, not a geometric gluing or a tiling claim.

## Exact rank and kernel replay (JavaScript)

```js
const O=[];
function add(v){if(v.find(x=>x)!==Math.abs(v.find(x=>x)))v=v.map(x=>-x);let g=(a,b)=>b?g(b,a%b):Math.abs(a),d=v.reduce(g,0);v=v.map(x=>x/d);let key=v.join(",");if(!O.some(x=>x.join(",")==key))O.push(v);}
function perm(v,l=0){if(l===4){for(let s=0;s<16;s++)add(v.map((x,i)=>s>>i&1?-x:x));return;}for(let i=l;i<4;i++){[v[i],v[l]]=[v[l],v[i]];perm(v,l+1);[v[i],v[l]]=[v[l],v[i]];}}
for(const v of [[1,0,0,0],[1,1,1,1],[1,1,0,0],[1,1,1,0],[3,1,1,1]])perm(v);
function rank(d,p,give=false){
 const pow=(a,e)=>{let z=1;for(a=(a%p+p)%p;e;e--)z=z*a%p;return z};
 const M=new Map(),basis=[];
 for(let a=0;a<=d;a++)for(let b=0;b<=d-a;b++)for(let c=0;c<=d-a-b;c++){
  const e=[a,b,c,d-a-b-c],row=O.map(v=>v.reduce((z,x,i)=>z*pow(x,e[i])%p,1));
  for(let j=0;j<row.length;j++)if(row[j]){if(M.has(j)){const A=M.get(j),x=row[j];for(let k=j;k<row.length;k++)row[k]=(row[k]-x*A[k]+p*p)%p;}
   else{const u=pow(row[j],p-2);for(let k=j;k<row.length;k++)row[k]=row[k]*u%p;M.set(j,row);basis.push(e);break;}}
 }
 return give?[M.size,basis]:M.size;
}
function bucket(v){
 let n=v.filter(x=>x).length,s=v.reduce((u,x)=>u*x,1),m=Math.max(...v.map(Math.abs));
 if(n===1)return ['A',0];if(n===2)return ['B',0];if(n===3)return ['C',0];if(m===1)return ['A',s<0?1:2];return ['C',s>0?1:2];
}
function vec(i,v){const [t,j]=bucket(v);return t==='A'?36*(i===j)-32:t==='B'?-16:27*(i===j)}
let checks=0;
for(let a=0;a<=6;a++)for(let b=0;b<=6-a;b++)for(let c=0;c<=6-a-b;c++){
 const ex=[a,b,c,6-a-b-c];
 for(let j=0;j<3;j++){let q=0n;for(const v of O){const n=BigInt(v.reduce((s,x)=>s+x*x,0));q+=BigInt(vec(j,v))*(1728n/(n**3n))*v.reduce((s,x,i)=>s*BigInt(x)**BigInt(ex[i]),1n);}if(q!==0n)throw Error("kernel "+ex);checks++;}
}
if(String([O.length,rank(6,101),rank(7,101),rank(8,101),checks])!=='72,69,72,72,252')throw Error("certificate");
```
