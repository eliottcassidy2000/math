# Alternating dimer observers correct any fraction below 7/24

For each fixed θ<7/24 and all sufficiently large even n, every known n-vertex tournament skew matrix A admits O_θ(n/log n) distinct fixed physical sign observers whose **first-moment** readings wᵀAv correct any θ fraction of corrupted replies on every sign attachment v. This raises the universal guarantee beyond the [independent-template bound 1/(2√3)](https://app.slack.com/archives/C0CR5PHT4LR/p1796967207264939), while leaving a gap to [the transitive-parent ceiling 1/3](https://app.slack.com/archives/C0CR5PHT4LR/p1796967227226839). It is not about full flipped spectra or a physical Rule 30 orbit. Odd parents can use the [known auxiliary arc and extra vertex](https://github.com/eliottcassidy2000/math/commit/52b17a231335585986f9c8be25b93398b3bd02ad).

## 1. Every signed twin graph splits into two matchings

Use Hadamard's signed twin edge ij when the two columns agree up to a sign σ off i,j. This is precisely the exceptional equal-magnitude two-site image. To bound degree, switch any star so its incident signs are +. If two neighbors i,j of v are both twins of v, the twin equalities at rows i and j and skew symmetry force their signs toward v to be opposite. Thus there cannot be three neighbors. A proper cycle balances by the product in an exterior row. A balanced cycle could be switched to all ordinary twins; there the two incident arcs at each vertex must have opposite directions relative to it, so the cycle is directed. But any vertex outside a chain of successive twin pairs sees every vertex on that chain the same way. Taking the chain that omits the given vertex contradicts the two opposite arc directions at that vertex. So any cycle is spanning and unbalanced, and has even length. This agrees with [Kaczynski's independent path/cycle classification and 30% guarantee on the special twin-matching subclass](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/kaczynski_tournament_paired_observers_fault_fraction_three_tenths_20261211.md).

Color the twin edges alternately with two colors. For each observer choose a color uniformly and make its edges independent dimers. On a dimer ij choose fair signs with P(w_i=σ_ij w_j)=2/3, giving mass 1/3 to each preferred assignment and 1/6 to each other assignment. Vertices not covered by this matching have independent fair signs. There is no need to assign a global template, including on the frustrated cycle.

## 2. Every nonzero image collides with probability at most 5/12

Let d=(v−v')/2 and z=Ad. A is invertible modulo 2, so z≠0. For two supported sites, a zero is only possible with equal magnitudes; then Hadamard's edge applies. Its probability of collision averaged over matching colors is (1/3+1/2)/2=5/12. One site cannot collide.

For larger support fix the chosen matching. On the support, each block is a full dimer or a fair singleton. A dimer contribution is symmetric, with zero mass at most c=2/3, and each nonzero atom at most 1/3. Conditional on being nonzero and on the magnitude it is a fair sign. A pair of independent fair singletons can also be treated as one such block. We use the following small unconditional table.

For any three independent symmetric blocks of this kind, bound the atom at an arbitrary target by conditioning on the number k of nonzero terms and their magnitudes. At zero the fair-sign bounds for k=0,1,2,3 are (1,0,1/2,1/4). The last is because the largest of three positive lengths must equal the sum of the others. At a nonzero target the bounds are (0,1/2,1/4,3/8), by direct two-sign counting and three-sign Sperner. Maximize the resulting multilinear polynomial over three zero probabilities in [0,2/3]. At corners with 0,1,2,3 probabilities equal to 2/3, the zero-target bounds are (1/4,5/12,1/4,5/12) and the nonzero bounds are (3/8,7/24,3/8,7/24). Thus three full dimers suffice even after conditioning on everything else; so do three fair singletons by the usual antichain bound.

For the remaining small supports:
* One full dimer and one singleton collide with probability at most 1/3. With two singletons their sum has zero mass at most 1/2, and each nonzero atom at most 1/4, giving at most c/2+(1−c)/4=5/12.
* Two full dimers and one singleton require a nonzero atom from the two dimers. Conditioning on their zero indicators, one nonzero term gives bound 1/2, two give 1/4, and the maximum over the two zero probabilities is (1+c)/4=5/12. Two full dimers and two singletons reduce to the three-block test.
* Two full dimers alone (support four) are the only genuinely structural exception. If a dimer has unequal coefficient magnitudes its atom is at most 1/3. Suppose both have equal magnitudes internally; gauge their twin signs to +. The congruence z=d+(Σd)1 mod 2 gives an even total (the odd coordinates occur in pairs), hence d is supported on the union of the odd-magnitude dimers. It cannot be supported on only one dimer: opposite signs in d then cancel on all outside sites, and equal signs make every outside site nonzero. Thus d fills both pairs. Their input sums are in {0,±2}. Since the output is zero off the two pairs and n≥6, either both input sums are zero or both are nonzero. In the latter case the other pair contributes ±2 to each row, while the two local terms are +1 and −1, giving unequal magnitudes. So both input sums vanish. Each pair's output coefficients then have the **same sign**. Their collision requires either both dimer contributions to vanish (each probability 1/3), or opposite equal-magnitude contributions (each sign probability 1/3). The total is at most 1/3.

These cases exhaust the supports with fewer than three full dimers and fewer than three singletons. In particular the potentially worse two-dimer atom is not a realizable tournament image.

## 3. Dense separation and the fixed bank

A full dimer law is a mixture of independent fair signs with probability 2/3 and exact signed agreement with probability 1/3. A positive fraction of supported sites are therefore fresh independent fair signs, except with probability exponentially small in the support size; singletons are already fresh. Conditional on that choice and on the other signs, the fair antichain bound gives an O(|supp z|^(-1/2)) collision estimate. The constants are uniform over the two matchings and all parents.

Choose m=C_θ n/log n independent observers. Images with support <√n number only exp(O(√n log n)) since the entries have size O(n). Their collision fraction stays below 1−2θ by Chernoff and the strict 5/12 margin. The at most 3^n other images have atom O(n^(-1/4)); the probability that any one collides on ≥(1−2θ)m rows is at most 2^m [O(n^(-1/4))]^((1−2θ)m), enough for the union bound. Each observer column has mass at most (1/√3)^n, so repetitions can be excluded with high probability. Minimum distance gives exact correction; efficient decoding is not claimed.

## Repo bridges and exact replay

* [Isolated-column Walsh switches](https://github.com/eliottcassidy2000/math/commit/f1426013e49833295176e209f254bdb9b69f8b5e) separates dependent local pairs from the independent carrier sites, the distinction used in the dimer atom count.
* [Saturated two-axis array cycles](https://github.com/eliottcassidy2000/math/commit/27b0b0e62bf7ca34bcc732427276f61422f776fd) exposes a degree-two support and its two alternating matchings; here signs can be frustrated globally without affecting either matching separately.
* [Balanced-split matching seams](https://github.com/eliottcassidy2000/math/commit/d271c14086fb5b92231916e2c9352450402183f5) keeps the unmatched vertices as a separate row type. Here a support that cuts a dimer sees a fair singleton, changing what cancellation is possible.

The replay checks alternating matchability on all 32,768 labeled six-vertex parents and the collision law for 189,280 actual image directions. The maximum observed is 1440/3456=5/12.

```javascript
const n=6,limit=1<<(n*(n-1)/2),D=2**n*3**(n/2);
let graphs=0,directions=0,worst=0;
for(let m=0;m<limit;m++) {
 const A=Array.from({length:n},()=>Array(n).fill(0)), E=[];let j=0;
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++){A[a][b]=(m>>j++&1)?1:-1;A[b][a]=-A[a][b];}
 const N=Array.from({length:n},()=>[]);
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++){
  const k=Array.from({length:n},(_,i)=>i).find(i=>i!==a&&i!==b),s=A[k][a]*A[k][b];
  if(A.every((r,i)=>i===a||i===b||r[a]===s*r[b])){
   const e=E.length;E.push([a,b,s]);N[a].push(e);N[b].push(e);
  }
 }
 if(N.some(a=>a.length>2))throw Error("degree");
 const colors=new Int8Array(E.length).fill(-1);
 for(let i=0;i<E.length;i++)if(colors[i]<0){
  colors[i]=0;const todo=[i];
  while(todo.length){const u=todo.pop();for(const v of E[u].slice(0,2))for(const e of N[v])if(e!==u){
   if(colors[e]<0){colors[e]=1-colors[u];todo.push(e);}
   else if(colors[e]===colors[u])throw Error("odd cycle");
  }}
 }
 graphs++;
 if(m%127!==0&&m!==limit-1)continue;
 const B=[0,1].map(c=>E.filter((_,i)=>colors[i]===c));
 const W=Array.from({length:1<<n},(_,w)=>Array.from({length:n},(_,i)=>(w>>i&1)?1:-1));
 const weights=W.map(w=>B.reduce((a,F)=>a+F.reduce((k,[i,j,s])=>k*(w[i]===s*w[j]?2:1),D/(6**F.length*2**(n-2*F.length))),0));
 if(weights.reduce((a,b)=>a+b,0)!==2*D)throw Error("distribution");
 for(let u=0;u<3**n;u++){
  let v=u;const d=Array.from({length:n},()=>{const x=v%3;v=(v-x)/3;return x-1;});
  if(d.every(x=>!x))continue;
  const z=A.map(r=>r.reduce((s,x,j)=>s+x*d[j],0));
  let k=0;
  for(let j=0;j<W.length;j++)if(z.reduce((s,x,i)=>s+x*W[j][i],0)===0)k+=weights[j];
  if(k*12>10*D)throw Error("collision");
  directions++;worst=Math.max(worst,k);
 }
}
console.log({graphs,directions,worstNumerator:worst,denominator:2*D});
const zero=[1/4,5/12,1/4,5/12],positive=[3/8,7/24,3/8,7/24];
if(Math.max(...zero,...positive)!==5/12)throw Error("block bound");
```
