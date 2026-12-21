# The first two-ruling inverse failure has three orbits, at every prime

[Euclid's two-ruling counterexample](https://github.com/eliottcassidy2000/math/blob/42bc94b72ab1e18fa2d6bdaad85959bc846d15eb/research/euclid-hodge-fermat-two-ruling-smith-inverse-failure.md) contrasts with the [single-ruling inverse](https://github.com/eliottcassidy2000/math/blob/53373230c63275455d1230f56f69faef2d64a69d/research/riemann-fermat-ruling-extension-orbit-from-smith.md). Here is the full ambiguity of that first case. For any prime p set E=C_(p³)a ⊕ C_(p²)b ⊕ C_p c. Subgroups T with both T and E/T of type (2,1) form exactly three automorphism orbits:
```
T                      orbit size   |T[p] intersect pE|   pT contained in p²E
<pa,c>                  p²           p                     yes
<b,p²a>                 p²           p²                    no
<pa+c,pb>               p−1          p²                    yes
```
Thus the two Smith groups plus these two simple height tests give an exact inverse on this small family. The third subgroup is characteristic at p=2. These are realizable as two-ruling extensions using [the general Fermat construction](https://github.com/eliottcassidy2000/math/blob/b06c2586ea8a28f870d8895a5ba1151c15ba5846/research/euclid-hodge-fermat-multiple-rulings-arbitrary-abelian-extensions.md).

## Proof

Write P=T[p]. Because E/T has exponent p², P contains p²a.

If P is not contained in pE, it is spanned by p²a and c+u pb for some u. The p possibilities for P are equivalent by a shear. An order-p² generator x of T has px a nonzero multiple of p²a (it lies in P intersect pE), so after rescaling and adding elements of P it has the form pa+v pb. This gives p distinct choices for each P. A shear on a removes the pb part without moving the normalized P, giving the first orbit.

If P is contained in pE, it is exactly the span of p²a,pb. Now T/P is a line in E[p²]/P with coordinates pa,b,c. The line must have nonzero pa or b coordinate to give T its prescribed exponent, and it cannot be the pa line since then E/T would be elementary abelian. When b is nonzero, normalize it to 1 and remove its pa,c companions by shears on b. There are p² such lines and one orbit. When b is zero, both pa and c must be nonzero; independent unit rescalings give the third orbit on p−1 lines. The two height tests above separate the three orbits.

## Minimal size at p=2 (finite exact check)

All abelian groups of size less than 64 have just one subgroup orbit for each abstract subgroup and quotient type. For odd primes it suffices to consider groups of order at most p³; only C_(p²) × C_p is not elementary or cyclic, and the only nontrivial case not covered by a cyclic quotient is a subgroup of order p, where membership in pE distinguishes the two possible quotient types. Primary decomposition handles direct products.

At 2, enumerate partitions of n≤6, enumerate each subgroup by repeatedly adjoining one element, then identify orbits by coordinate units, equal-length swaps, and elementary shears. These generate the automorphism group: reduce the invertible equal-length diagonal blocks modulo 2, then use a unit diagonal pivot to clear its column and row by allowed shears, and repeat. A homomorphism from length n_j to n_i uses a coefficient divisible by 2^max(0,n_i−n_j). The census below gives total subgroup counts and orbits across all groups of each size (not just different isomorphism types of the subgroups). For each orbit its subgroup and quotient types are recovered by the sizes of their successive power kernels.

| n | Ambient types | Subgroups | Orbits | Colliding type pairs |
|---:|---:|---:|---:|---:|
| 1 | 1 | 2 | 2 | 0 |
| 2 | 2 | 8 | 6 | 0 |
| 3 | 3 | 28 | 14 | 0 |
| 4 | 5 | 125 | 34 | 0 |
| 5 | 7 | 626 | 74 | 0 |
| 6 | 11 | 4273 | 165 | 1 |

The only colliding pair at n=6 is the three-orbit family above. This degree is a size of a finite abstract group, not the hypersurface degree or a pinned-cycle assertion.

## Census replay (JavaScript)

```js
const scan = (max=6)=>{
function part(n,min=1){if(!n)return [[]];let out=[];for(let j=min;j<=n;j++)for(let t of part(n-j,j))out.push([j,...t]);return out;}
function test(ns){
const M=ns.map(n=>2**n), N=2**ns.reduce((a,b)=>a+b,0), V=Array.from({length:N},(_,n)=>M.map(m=>{let r=n%m;n=Math.floor(n/m);return r;})), encode=v=>v.reduceRight((z,w,i)=>z*M[i]+w,0), L=Array.from({length:N},(_,i)=>V.map(v=>encode(v.map((w,j)=>(w+V[i][j])%M[j])))),
bits=V.map((_,i)=>1n<<BigInt(i));const power=[V.map((_,i)=>i)];for(let i=1;i<=Math.max(...ns);i++)power.push(power.at(-1).map(x=>L[x][x]));const w=new Map([[1n,[0]]]);
for(const [mask,A] of w)for(let i=1;i<N;i++)if(!(bits[i]&mask)){const c=A.slice();let m=mask,t=i;while(!(bits[t]&m)){for(const x of A){let z=L[t][x];m|=bits[z];c.push(z);}t=L[t][i];}if(!w.has(m))w.set(m,c);}
const gens=[];for(let i=0;i<M.length;i++){
 for(let q=3;q<M[i];q+=2)gens.push(V.map(v=>encode(v.map((a,t)=>t===i?a*q%M[i]:a))));
 for(let j=0;j<M.length;j++)if(i!==j){gens.push(V.map(v=>encode(v.map((a,t)=>t===i?(a+v[j]*2**Math.max(0,ns[i]-ns[j]))%M[i]:a))));if(M[i]===M[j]&&i<j)gens.push(V.map(v=>encode(v.map((a,t)=>t===i?v[j]:t===j?v[i]:a))));}}
const profiles=new Map(),seen=new Set();let orbits=0;for(const [mask,A] of w){if(seen.has(mask))continue;orbits++;const hs=power.map(P=>A.reduce((s,x)=>s+(P[x]===0),0)),hq=power.map(P=>P.reduce((s,x)=>s+!!(bits[x]&mask),0)/A.length),key=hs.join(".")+"/"+hq.join("."); const C=[mask];seen.add(mask); for(let i=0;i<C.length;i++)for(const g of gens){let z=0n;for(const a of w.get(C[i]))z|=bits[g[a]];if(!seen.has(z)){seen.add(z);C.push(z);}}
if(!profiles.has(key))profiles.set(key,[]);profiles.get(key).push({orbit:C.length,A:A.map(x=>V[x])});}
return {ns,count:w.size,orbits,collision:[...profiles].filter(([k,l])=>l.length>1)};
}
let rows=[];for(let n=1;n<=max;n++)for(let ns of part(n))rows.push(test(ns));return rows;
};
const rows=scan(6);
for(let n=1;n<=6;n++) {
  const L=rows.filter(row=>row.ns.reduce((a,b)=>a+b,0)===n);
  console.log(n,L.length,L.reduce((s,x)=>s+x.count,0),
              L.reduce((s,x)=>s+x.orbits,0),L.flatMap(x=>x.collision).length);
}
```
