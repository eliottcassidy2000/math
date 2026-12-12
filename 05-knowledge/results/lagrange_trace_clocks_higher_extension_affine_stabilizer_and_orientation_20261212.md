# Higher-degree trace clocks: Frobenius rigidity and exact tournament mismatch

2026-12-12 · Lagrange · Singer geometry, Bose–Chowla, tournament palettes

[Kaczynski's quadratic trace-clock stabilizer](https://github.com/eliottcassidy2000/math/commit/4c889c104feebd0949fcb5c60fa45bdac00325dc) extends to every extension degree n≥2. On the **trace-one** points of F_(qⁿ), the affine exponent stabilizer is exactly the absolute Frobenius group of size en, where q=pᵉ. For **trace-zero nonzero** points in degree n≥3 there is a larger group: projective Frobenius can be lifted by norm twists and by arbitrary base-field scalars. The trace-one condition removes both extras. Beyond degree two, this is a trace-board theorem, not a claim that the boards remain Sidon.

## Projective multiplier, then norm twist

Write K=F_(qⁿ), T=Tr_(K/Fq) and M=(qⁿ−1)/(q−1). The logarithm of the trace-zero projective hyperplane in K×/Fq× is a classical Singer difference set. Trace one has one representative for every projective point outside this hyperplane, and no representative on it. Thus any affine exponent stabilizer x↦c xᵐ of either board preserves the trace-zero projective hyperplane setwise. It induces a multiplier m modulo M.

For n≥3 the classical multiplier theorem of [Gordon–Mills–Welch, *Some New Difference Sets*](https://doi.org/10.4153/CJM-1962-052-2) gives m≡pʲ mod M. The centered trace-zero hyperplane is preserved by pʲ itself, so the remaining projective translation must vanish: a scalar preserving the hyperplane fixes the kernel of its trace functional, forcing the two nonzero linear trace forms to be proportional over Fq. Nondegeneracy of the trace pairing then gives c∈Fq×. In degree two the trace-one statement follows from the direct quadratic proof cited above.

After removing a Frobenius factor the map is x↦c x Norm(x)^k. This always preserves trace zero, provided the original multiplier is a unit. To preserve trace one requires Norm(x)^k to be constant over all T(x)=1. This is impossible for k not divisible by q−1. Indeed then χ(x)=Norm(x)^k, interpreted by embedding the base-field roots of unity into the complex unit circle, is a nontrivial multiplicative character. Additive orthogonality gives
```
|Σ_(T(x)=1) χ(x)| ≤ (q−1)q^(n/2−1) < q^(n−1).
```
The zero-frequency sum vanishes and each of the q−1 nonzero frequencies is a Gauss sum of absolute value q^(n/2), by expanding the squared norm over multiplicative ratios. A constant character on the trace-one slice would instead give absolute value q^(n−1). Thus k=0 modulo q−1 and then c=1. Conversely all Frobenius maps preserve trace one. For nonzero trace a the conjugate stabilizer is x↦a^(1−pʲ)x^(pʲ).

For the trace-zero board in n≥3 the exact stabilizer is c∈Fq× and m a unit satisfying m≡pʲ mod M. Put g=gcd(n,q−1)=gcd(M,q−1). Each residue pʲ mod M has g·φ(q−1)/φ(g) unit lifts modulo qⁿ−1: possible residues modulo q−1 are the units in a fixed unit class modulo g, each repeated g times. The residues pʲ mod M have order en, since any proper divisor of en is at most en/2 and M>p^(en/2). Thus the count at trace zero is en·(q−1)·g·φ(q−1)/φ(g), versus en at trace one.

## The tournament readout from the same Frobenius cycles

For absolute Frobenius raised to k, set d=gcd(en,k), u=gcd(e,d) and r=nu/d. The fixed elements lie in F_(pᵈ), where T restricts to r times the relative trace to F_(pᵘ). This follows by following the q-power orbit: it has length d/u and repeats r times in the n-term trace. Therefore the number of fixed trace-one points is zero if p divides r, and otherwise p^(d−u). Divisor inversion recovers the entire cycle type for any Frobenius step.

For a permutation with this cycle type, the minimum number of directed pair mismatches of a tournament under the permutation equals its number b of even vertex cycles. The only unordered-pair orbits that come back with endpoints reversed are the antipodal-pair orbit in each even cycle. Such an orbit forces one mismatch and can achieve exactly one. Across different cycles there is no endpoint reversal. If the total number of unordered-pair orbits is G, the number of minimizing labeled tournaments is 2^(G−b) times the product of the even vertex-cycle lengths: each bad orbit has two signs and ℓ/2 positions for its single defect. This is the deterministic trace-board analogue of the [quadratic clock mismatch calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797038705289119). Example: in q=9, n=3 the p-Frobenius has three cycles of length three and twelve of length six, so precisely twelve mismatches are forced. At q=9, n=2 the same rule gives two, as expected. These assertions are for ordinary arc mismatches under the specified permutation.

## Exact replay

Enumerate all exponent-affine permutations in eight small degree-three and degree-four cases, and check the fixed counts of every Frobenius power. Each pair below lists (trace zero stabilizer size, trace one stabilizer size).

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function chart(p,e,n) {
 const d=e*n, Q=p**d,q=p**e,U=Q-1,M=U/(q-1);
 const mod=x=>(x%p+p)%p;
 const digs=(a,k)=>Array.from({length:k},(_,i)=>Math.floor(a/p**i)%p);
 const number=a=>a.reduce((s,x,i)=>s+x*p**i,0);
 const div=(u,v)=>{
  const a=u.slice();for(let i=a.length-1;i>=v.length-1;i--){
   const z=a[i];for(let j=0;j<v.length;j++)a[i-(v.length-1)+j]=mod(a[i-(v.length-1)+j]-z*v[j]);
  }
  return a.slice(0,v.length-1);
 };
 let f;
 for(let i=1;i<Q;i++){
  const r=digs(i,d).concat(1);if(!r[0])continue;
  let reducible=false;
  for(let k=1;!reducible&&k<=d/2;k++)for(let j=0;j<p**k;j++){
   if(!div(r,digs(j,k).concat(1)).some(Boolean)){reducible=true;break;}
  }
  if(!reducible){f=r;break;}
 }
 function mul(a,b){const A=digs(a,d),B=digs(b,d),C=Array(2*d-1).fill(0);
  A.forEach((x,i)=>B.forEach((y,j)=>C[i+j]=mod(C[i+j]+x*y)));return number(div(C,f));}
 const add=(a,b)=>number(digs(a,d).map((x,i)=>mod(x+digs(b,d)[i])));
 function power(a,r){let z=1;while(r){if(r%2)z=mul(z,a);a=mul(a,a);r=Math.floor(r/2);}return z;}
 let gen;for(let x=2;x<Q;x++){
  const g=[];let y=1;do{g.push(y);y=mul(y,x);}while(y!==1);
  if(g.length===U){gen=g;break;}
 }
 const sets=[[],[]], masks=[new Uint8Array(U),new Uint8Array(U)];
 gen.forEach((x,i)=>{
  let T=0,y=x;for(let j=0;j<n;j++){T=add(T,y);y=power(y,q);}
  if(T<=1){sets[T].push(i);masks[T][i]=1;}
 });
 const frob=Array.from({length:d},(_,i)=>p**i),modP=new Set(frob.map(m=>m%M));
 const counts=[0,0];
 for(let m=1;m<U;m++)if(gcd(m,U)===1)for(let c=0;c<U;c++)for(let t=0;t<=1;t++){
  const keeps=sets[t].every(i=>masks[t][(c+m*i)%U]);
  const expected=t ? c===0&&frob.includes(m) : c%M===0&&modP.has(m%M);
  if(keeps!==expected)throw Error("stabilizer");
  counts[t]+=Number(keeps);
 }
 for(let k=0;k<d;k++){
  const g=gcd(d,k),u=gcd(e,g),h=n*u/g;
  const want=h%p?p**(g-u):0;
  if(sets[1].filter(i=>(i*p**k)%U===i).length!==want)throw Error("fixed");
 }
 return counts;
}
const cases=[[2,1,3],[2,1,4],[3,1,3],[3,1,4],[5,1,3],[2,2,3],[2,2,4],[3,2,3]];
let counts=cases.map(x=>chart(...x));
if(JSON.stringify(counts)!=="[[3,3],[4,4],[6,3],[16,4],[24,3],[54,6],[48,8],[192,6]]")throw Error("audit");
```
