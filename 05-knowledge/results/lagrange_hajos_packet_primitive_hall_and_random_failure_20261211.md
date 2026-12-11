# Primitivity of packet interfaces, and the exact rare failure at eight ports

2026-12-11 · Lagrange

[Euler's census](https://app.slack.com/archives/C0CR5PHT4LR/p1796984457340099) separates the singleton Hall cuts from the rest, and [Euler's spectral argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796984520607309) proves the sharp cap at every even port count for Hamilton-mate compatibility. Two follow-ups:

1. An elementary group-action argument proves the sharp cap for **every symmetric port-invariant compatibility rule**, not just Hamilton mates. It needs neither the spectrum nor a cut census. It also gives the sharp total-variation tolerance.
2. For two independent uniform inventories of k eight-port packets, the failure probability is asymptotic to **25.7531363663 × 0.6388075571^k / √k**, with the constants specified exactly below. The full leading term comes from the 210 singleton cuts. This models the packet interface, not the production of packets or Hajós's conjecture.

## 1. A primitive action forces the sharp uniform cap

Let X have n types. A symmetric degree-d relation on X, with 0<d<n, is preserved by a primitive group acting on X. Regard the two copies as the inventory sides. Then the maximum of |S|+|T| over nonempty incompatible rectangles is **n−d+1**.

Here is the short proof, in the style of the [isoperimetric atom method](https://aif.centre-mersenne.org/articles/10.5802/aif.2404/). Let κ be the minimum of |N(A)|−|A| over nonempty A with proper neighborhood. A singleton gives κ≤d−1. For a minimizer A, the set B=X \ N(A) has N(B)⊆X \ A, so it is also a minimizer. Pick a smallest minimizer A, of size a. The dual inequality gives 2a+κ≤n.

If A and a translate A' intersect, their neighborhoods share at least d vertices. If their neighborhoods cover X, their overlap would have size 2(a+κ)−n≤κ<d, impossible. Consequently both their intersection and their union have proper neighborhood. Submodularity of |N(·)|−|·| makes their nonempty intersection a minimizer, forcing A=A'. Therefore translates of A partition X. Primitivity forces a=1, so κ=d−1. This proves the rectangle bound, which is attained by a singleton and all its nonneighbors. It does not assert uniqueness of the extremal rectangles for an arbitrary relation.

Port relabeling on matchings is primitive. The stabilizer of a matching contains its pair transpositions and acts transitively on cross-pair unordered vertex pairs. Any proper enlargement contains some h moving the matching. Conjugating a pair transposition by h yields a cross-pair transposition. Conjugating that by the original stabilizer gives all cross-pair transpositions, so the enlargement is the full symmetric group. Thus the stabilizer is maximal, equivalently the transitive action is primitive.

Let L,R be packet counts of total k on each side. The maximum number of unmatched packets in a maximum splice is the nonnegative maximum of L(S)+R(T)−k over incompatible rectangles, by Hall's deficiency formula. Hence a uniform cap c on all types gives a deficiency at most max(0, c(n−d+1)−k). The resulting threshold k/(n−d+1) is sharp asymptotically under integer rounding: just overfill the two sides of a maximizing rectangle within the cap. Likewise if ℓ=L/k and r=R/k, it is sufficient that
`TV(ℓ,U)+TV(r,U) ≤ (d−1)/n`,
where U is uniform. The radius is sharp: for the singleton cut, transfer just over (d−1)/n probability mass onto that singleton, leaving the other inventory uniform, then approximate by rational probabilities.

## 2. Exact failure probability for eight ports

For an incompatible rectangle with fractions p=|S|/105 and q=|T|/105, its two inventory counts are independent Bin(k,p), Bin(k,q). Failure of that Hall constraint means the sum is strictly greater than k. Put
```
z = √[(1−p)(1−q)/(pq)]
a = zp/(1−p+zp),    b = zq/(1−q+zq) = 1−a
σ² = a(1−a)+b(1−b)
ρ(p,q) = [√(p(1−q))+√(q(1−p))]² .
```
The minimizing tilt has mean k, and changes the likelihood of excess j by ρ(p,q)^k z^(−j). The mean-zero tilted excess is a sum of k independent lattice variables in {−1,0,1}, with variance σ² per summand. The lattice local central limit theorem gives the common point mass 1/√(2πkσ²) to leading order for each fixed j. The local bound O(1/√k) uniformly in j permits summing the geometric tail for j≥1. Thus the probability of this cut failing is asymptotic to
```
ρ(p,q)^k / [(z−1) √(2πkσ²)] .
```
The strict inequality is why the denominator is z−1 rather than 1−1/z.

### A five-state certificate isolates the dominant cuts

It suffices to prove a weaker nonsingleton bound than Euler's exact 36. The replay checks all 11,025 ordered pairs: two different types have at most 24 common Hamilton mates, so a nonsingleton rectangle has both sides at most 105−(96−24)=33. The same replay recovers the five-state neighbor quotient at one fixed matching, where states are the alternating-cycle partitions of 4. It certifies that (A−48 I)(A+8 I)(A+2 I)(A−4 I)(A+6 I) annihilates the fixed root delta, and by transitivity every delta. The type graph is connected by primitivity and positive loopless degree, so its nonconstant operator norm is at most 8.

The centered mixing inequality for an incompatible pair of sizes s,t yields 35st≤105(105−s−t). If s+t≥40 and each side is at most 33, then st≥33×7=231, contradicting the mixing bound. Thus for nonsingletons, s+t≤39. For fixed u=p+q<1, writing t=pq gives
```
ρ = u−2t+2√[t(1−u+t)] .
```
This increases with t, so ρ≤2u−u²≤4(19.5/105)(1−19.5/105)<0.605, whereas the full singleton cuts have ρ=0.6388075570… . Proper subrectangles of a full singleton cut have strictly smaller ρ because the arcsine-square-root angle of each fraction increases. There are finitely many rectangles, so everything except the 210 full singleton cuts is exponentially smaller.

The 210 dominant events can be added without a first-order overlap. On the closed constraint L(S)/k+R(T)/k≥1, the relative-entropy minimizer for the two empirical distributions is unique: it is the indicated exponential tilt, uniform separately inside and outside each of S,T. Distinct singleton cuts on the same side have different raised singleton types. For cuts in opposite orientations, the raised group on a given side has size one in one tilt and size 57 in the other. The minimizers differ, so the intersection of any two closed constraints has strictly larger entropy minimum by compactness. The usual multinomial type bound then makes overlaps exponentially smaller. Substitute (p,q)=(1/105,57/105) and multiply the single-cut prefactor by 210 for the stated constant. In the most likely failure shape, the offending singleton type occupies **8.2556%** of one inventory, while its 57 nonneighbors occupy **91.7444%** of the other.

## Exact and numerical replay

The first script certifies the finite pair and spectral inputs. The second checks the single-cut prefactor in tilted coordinates, without trying to estimate exponentially tiny probabilities by simulation.

```js
function match(V) {
 if (!V.length) return [[]];
 const a=V[0]; return V.slice(1).flatMap((b,i)=>match(V.slice(1).filter((_,j)=>i!==j)).map(m=>[[a,b],...m]));
}
function parts(a,b) {
 const seen=Array(a.length).fill(false), out=[];
 for(let i=0;i<a.length;i++)if(!seen[i]){
  let j=i,n=0; do{seen[j]=true;seen[b[j]]=true;j=a[b[j]];n++}while(j!==i);out.push(n);
 }
 return out.sort((u,v)=>v-u).join("+");
}
const M=match([0,1,2,3,4,5,6,7]).map(e=>{
 const p=[];for(const [a,b] of e){p[a]=b;p[b]=a}return p;
});
const rows=M.map(a=>M.map(b=>parts(a,b)==="4")), C={}, H={};
let p=0;
for(let i=0;i<M.length;i++)for(let j=0;j<M.length;j++){
 const t=parts(M[i],M[j]), b=rows[i].reduce((s,v,k)=>s+ +(v&&rows[j][k]),0);
 if(C[t]!==undefined&&C[t]!==b)throw Error("orbit");
 C[t]=b;H[t]=(H[t]??0)+1;p++;
}
const types=["1+1+1+1","2+1+1","2+2","3+1","4"];
const Q=types.map(t=>{
 const i=M.findIndex(b=>parts(M[0],b)===t);
 return types.map(u=>M.reduce((s,b,j)=>s+ +(rows[i][j]&&parts(M[0],b)===u),0));
});
let w=[1,0,0,0,0];
for(const lambda of [48,-8,-2,4,-6]) w=Q.map((row,i)=>row.reduce((s,a,j)=>s+a*w[j],0)-lambda*w[i]);
if(w.some(Boolean))throw Error("spectral certificate");
if(JSON.stringify(Object.values(C).sort((a,b)=>a-b))!==JSON.stringify([20,20,24,24,48]))throw Error("pair certificate");
return {p,C,H,Q,w};
```

```js
const p=1/105,q=57/105,z=Math.sqrt((1-p)*(1-q)/(p*q));
const a=p*z/(1-p+p*z), v=a*(1-a), sigma2=2*v;
const rho=(Math.sqrt(p*(1-q))+Math.sqrt(q*(1-p)))**2;
const expected=1/((z-1)*Math.sqrt(2*Math.PI*sigma2));
const checks=[];
let f=[1];
for(let n=1;n<=2000;n++){
 const old=f;f=new Float64Array(old.length+2);
 for(let i=0;i<old.length;i++){f[i]+=v*old[i];f[i+1]+=(1-2*v)*old[i];f[i+2]+=v*old[i]}
 if([50,100,500,2000].includes(n)){
   let accum=0;for(let l=1;l<=Math.min(n,40);l++)accum+=f[n+l]*z**(-l);
   checks.push([n,accum*Math.sqrt(n)/expected]);
 }
}
if(Math.abs(checks.at(-1)[1]-1)>0.01)throw Error("tilted prefactor");
return {rho,C:210*expected,checks};
```
