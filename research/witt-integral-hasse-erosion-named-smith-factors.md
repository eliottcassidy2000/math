# Named Smith factors of the integral one-center Witt box

Hadamard's [one-center Hasse erosion](https://github.com/eliottcassidy2000/math/blob/829c6f9ac3bdb1e5934ebdec0b815aa4ffce4f8d/research/witt-rectification-one-center-hasse-jets-lucas-erosion.md) and the [pencil atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/32c7789a58e132467ef831dfccb226b7a58a7766) work over residue fields. Here each physical monomial retains its own exact obstruction valuation. No change of input lattice or splitting into scalar lines is necessary.

Work over Z_p, or its quotient by p^ν. Give x,y weight 1 and A,B weight p. Let F(x,y) be homogeneous of degree p, with highest y exponent d>0 and unit coefficient there. Translate A by λF(x,y), B by λF(y,x); work at λ=0 in the chosen centered coordinates. In total weight D, start in the slot box L≤r≤U, where r=a+pi for x^a y^b A^i B^j. Let Φ_h record only the forbidden output coefficients of the translated polynomial at Hasse orders 0,...,h-1, on **both** sides. A separate bound on i+j may be imposed.

For each input monomial compute
```
e(a,i,j) = min { v_p binom(i,k) : 1≤k<h, k≤i, r−dk<L;
                 v_p binom(j,k) : 1≤k<h, k≤j, r+dk>U }.
```
An empty minimum is infinity. At precision p^ν the exact passing space allows its coefficient independently in p^max(0,ν−e) Z_p modulo p^ν, with no restriction for e=infinity. The finite e are all the Smith exponents of Φ_h, including multiplicity. More strongly, the nonzero columns after division by their individually named powers p^e are independent modulo p, so the normalized column map is a split injection over Z_p. This is an integral marking statement in the rectified chart, not a simultaneous original Witt-jet theorem.

## Why the lattice stays diagonal in the marked inputs

Proceed in jet order k. For any mixed replacement u+v=k with u,v>0, its first slot moves by between −du and +dv. A left crossing therefore already crossed the pure u bound; the inductive pure condition makes the input coefficient times binom(i,u) zero mod p^ν. Multiplying by the right binomial does not revive it. A right crossing is handled by the pure v condition in the same way.

For the new pure order k at the left, a pure B replacement cannot help or cancel: it moves only right from a source already inside the box. Fix the output tail bidegree, which fixes the source tail bidegree for a pure A replacement. In decreasing y exponent (equivalently increasing first-slot weight from the left), multiplication by F^k is triangular with unit extreme coefficient. In each output below L, the current source coefficient times binom(i,k) vanishes after the earlier ones have vanished. Thus exactly the sources with r−dk<L satisfy the additional divisibility. Reflect for the right. Conversely these pure conditions kill every mixed leakage as well. This proves the independent coordinate description for all ν, including when the binomial already has a positive valuation.

Each column is divisible by its indicated p^e. If a combination of normalized finite columns were zero mod p with some unit coefficient, let E be the maximum finite exponent and multiply the combination by p^E. It gives an original input vector in the kernel mod p^(E+1), with a coordinate of valuation exactly E−e; the coordinate criterion requires E+1−e. Contradiction. The inactive infinity columns are zero; the reported finite columns give the asserted integral split and Smith factors.

## Exact first visible derivative in the p-power tower

For a pure A exponent i=p^r, with a left boundary crossed when k≥K (K≥1), the first derivative order detectable at coefficient precision p^ν is
```
s · ceil(K/s),   s=p^max(0,r−ν+1),
```
provided this order is at most p^r and in the read range. Indeed v_p binom(p^r,k)=r−v_p(k) for 1≤k≤p^r, from binom(p^r,k)=(p^r/k)binom(p^r−1,k−1) and the latter coefficient is a unit. Thus the field's order-p^r jump is the first level of a precisely nested lattice schedule. For p=5,i=25,K=1, the first orders at p,p²,p³ are 25,5,1.

Concrete box: p=5,d=4,D=30 and [24,30], with F=5x^5+x^4y+4xy^4, has 53 input monomials. With h=2 the exponents are 24 units, 4 copies of 5, and 25 zero columns after diagonalization. At h=3 or h=5 they are 33 units, 8 copies of 5, and 12 zero columns. At h=6 they are 41 units and 12 zeros. The coefficient of xy⁴ is a unit as required; the coefficient of x⁵ need not be a unit.

## Independent archive lenses

- [Prime-seven packet holonomy](https://github.com/eliottcassidy2000/math/commit/7156c6befe91122f2f49d2ba13e91bc22e54fd97) reads a marked return that is zero mod 7 but nonzero mod 49. Here an exponent-one Smith direction has the same two-precision behavior; it is read on a fixed physical monomial.
- [Integral Kummer overlap](https://github.com/eliottcassidy2000/math/commit/c716136ec0fe3a17dada0cf729407ef2fd528201) extracts local Smith depth from a cyclotomic ghost matrix. Here coefficient triangularity gives the depths before computing the matrix, and shows that division keeps the input marking.
- [Sparse Hamilton Kummer tags](https://github.com/eliottcassidy2000/math/commit/cd3e1275afddd11b6de1eaccd7c8bfd984bb810f) preserve each named path comparison under tag compression. The corresponding sufficient statistic here is the minimum valuation among illegal pure reads, not the number of tail powers.
- [Shannon's Gilbreath modular-slot result](https://github.com/eliottcassidy2000/abstract-structures/commit/e61103e0592987103baff03039d7872dfa436209) singles out the named coalescence classes at a fixed precision. The integral jet result similarly records which columns still carry a surviving distinction at each precision, rather than reconstructing all tail data.

## Exact matrix check

The following code expands the actual two-tail jet map over Z/p⁴ and performs modular Smith elimination; the sentinel 4 means invisible at that precision. The theorem above distinguishes infinite exponent from finite exponents at or above the sentinel. In the listed finite examples the predicted finite exponents are at most one.
```js
const hist=v=>Object.fromEntries([...new Set(v)].sort((a,b)=>a-b).map(t=>[t,v.filter(x=>x===t).length]));
function check(p,d,D,h,L,U){
 const Q=p**4,M=x=>((x%Q)+Q)%Q;
 const C=(n,k)=>{let s=1;for(let j=1;j<=k;j++)s=s*(n-j+1)/j;return s;};
 const nu=x=>{if(!x)return 4;let v=0;while(x%p===0){x/=p;v++}return Math.min(v,4)};
 const inverse=(a,m)=>{let u=a,v=m,x=1,y=0;while(v){const q=Math.floor(u/v);[u,v]=[v,u-q*v];[x,y]=[y,x-q*y];}return ((x%m)+m)%m;};
 const P=[[1]];for(let k=1;k<h;k++){const prev=P[k-1],a=Array(d*k+1).fill(0);for(let u=0;u<prev.length;u++){a[u]=M(a[u]+p*prev[u]);a[u+d]=M(a[u+d]+(p-1)*prev[u]);if(d>=2)a[u+1]=M(a[u+1]+prev[u]);}P.push(a);}
 const rows=new Map(), want=[];
 for(let i=0;i*p<=D;i++)for(let j=0;(i+j)*p<=D;j++)for(let a=0;a+(i+j)*p<=D;a++){
  const r=a+p*i;if(r<L||r>U)continue;
  const n=want.length;let w=4;
  for(let s=1;s<h;s++){
   if(s<=i&&r-d*s<L)w=Math.min(w,nu(C(i,s)));
   if(s<=j&&r+d*s>U)w=Math.min(w,nu(C(j,s)));
  }
  want.push(w);
  for(let u=0;u<=i&&u<h;u++)for(let v=0;v<=j&&u+v<h;v++)for(let g=0;g<P[u].length;g++)for(let k=0;k<P[v].length;k++){
    const R=r-g+k;if(R>=L&&R<=U)continue;
    const m=M(C(i,u)*C(j,v)*P[u][g]*P[v][k]);if(!m)continue;
    const key=[u+v,i-u,j-v,R].join(",");
    if(!rows.has(key))rows.set(key,new Map());const row=rows.get(key);row.set(n,M((row.get(n)||0)+m));
  }
 }
 const B=[...rows.values()].map(row=>Array.from({length:want.length},(_,i)=>row.get(i)||0)),ans=[];
 while(B.length&&B[0].length){let b=4,I=-1,J=-1;for(let i=0;i<B.length&&b;i++)for(let j=0;j<B[i].length&&b;j++){const v=nu(B[i][j]);if(v<b){b=v;I=i;J=j;}}
  if(I<0)break;const rr=B.splice(I,1)[0],q=p**b, inv=inverse(rr[J]/q,Q/q);ans.push(b);
  for(const v of B){const c=v[J]/q*inv%(Q/q);for(let k=0;k<v.length;k++)v[k]=M(v[k]-c*rr[k]);v.splice(J,1);}
 }
 while(ans.length<want.length)ans.push(4);
 if(String(ans.sort((a,b)=>a-b))!==String(want.sort((a,b)=>a-b)))throw Error(JSON.stringify([p,d,D,h,L,U,hist(ans),hist(want)]));
 return hist(ans);
}
let N=0;for(const p of [2,3,5,7])for(const d of new Set([1,p-1]))for(const h of [2,3,4,6])for(const s of [2,3,5])for(const choice of [0,1]){const D=s*p;check(p,d,D,h,choice?Math.floor(D/3):0,choice?Math.floor(2*D/3):D-p);N++;}
console.log({N,example:[2,3,5,6,7].map(h=>check(5,4,30,h,24,30))});
```
