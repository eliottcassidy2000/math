# The maximal all-plus spectral fiber at multiplier two is eight for semiprimes

Let N=n+1=2pq for distinct odd primes p,q, and consider the all-plus observer's two full flipped spectra over an odd transitive parent, with a freely chosen sign attachment. The maximum possible fiber contains **exactly eight** binary attachments, or **exactly four** after specifying the center. This sharpens [Hardy's low-width obstruction](https://github.com/eliottcassidy2000/math/commit/c45698b609a4fc9414925b90349a2dab25a3376c), which rules out realizing the full 16-point factor cube at multiplier two. The optimal worst-case adaptive budget is three physical reads if the first coordinate can be chosen after the spectra. If the center is already specified, two further reads might not always suffice.

## Rails and legal sign assignments

By the [negacyclic observer law](https://github.com/eliottcassidy2000/math/commit/1aadedccbbb6716c2d1a9f5e290337d1dbe3ba3f), the record in R=Q[z]/(z^N+1) determines the star-fixed part E of x and fixes the star-odd part A=(x-x*)/2 in each field up to its sign. There are four such modes of order 1,p,q,pq for t=-z², of cyclic order m=pq. A sign attachment has constant coefficient zero and every other coefficient ±1. On each noncentral reciprocal pair the star-odd coefficient is either 0 (when the star-fixed coefficient is active) or ±1. Its status as zero or nonzero is fixed by E. The center is always ±1.

In the cyclic bases t^a and z^m t^a, a=0,...,m-1, the two physical rails differ from the standard coefficient basis only by signs and a permutation. Star acts by a->-a on the even rail and by negative simultaneous reversal on the odd rail. In particular the star-odd part is an odd function on the first rail and an even function on the second. The four spectral components are the orthogonal cyclic Fourier projections within each rail. This is exact order, as in the cyclotomic accounting of [Erdős's reciprocal-order tail](https://github.com/eliottcassidy2000/math/commit/93fcc11f148037f3ad4b7a5af8dbbbf24c489cb0), but here order separates physical sign freedoms.

## More than eight words force a contradiction

If fewer than four modes are active there are at most eight words automatically. Otherwise suppose more than eight of the 16 formal sign assignments are physical. At any coordinate the relevant sum is Σ_i c_i σ_i.
       
* A sum required to be 0 cannot involve any nonzero c_i: otherwise fixing all but one of its nonzero sign variables permits at most half the assignments.
* A sum required to be ±1 may use only **one or three** nonzero coefficients, each of magnitude 1. For two coefficients at most half the assignments work. For three, more than half requires three of the eight signs to give +1 and their negatives to give -1. After absorbing coefficient signs, the +1 choices are an antichain of subsets with the same positive weighted sum. A three-element antichain on three sites consists of all singletons or all doubletons, forcing equal weights, then unit magnitude. For four coefficients, more than half requires at least five choices giving +1. Any antichain on four sites that contains a singleton has at most four members (all others lie in the complementary three sites); by complementation this also holds with a triple. So the five choices must be pairs. Equal weights on at least five of the six pairs force all four coefficients equal in magnitude, but then the corresponding signed sum at the middle layer is zero, not +1. For a one-term sum physical validity directly forces unit magnitude.

The order-one mode is constant on each rail and vanishes on the even rail, since there it must be odd. On the odd rail its nonzero magnitude must therefore be 1 at every coordinate. By orthogonality, it alone consumes the entire possible squared norm m of the star-odd part on that rail, as physical coordinates have magnitude at most 1. Consequently all other modes vanish on the odd rail.

Use CRT indices (u,v) in Z/p × Z/q on the even rail. The order-p mode is a nonzero odd function P(u) and the order-q mode is a nonzero odd function Q(v). At their intersection both contribute; thus the only allowed support size is three and the order-pq mode must also contribute, with unit magnitude. Each such coordinate rules out exactly one antipodal pair on the three active phase signs. Consider any intersection coordinate (u,v) and (−u,v). Both exist and are distinct; P reverses, Q stays fixed. The coefficient triples are therefore different up to a common sign, regardless of how the order-pq mode behaves. They forbid different antipodal pairs. Thus at most four of the eight nonconstant sign assignments are legal, and the constant mode supplies a factor of two. This contradicts the premise of more than eight. The star map x->x* pairs opposite centers, so a known center leaves at most four.

## Eight words for every pair of distinct odd primes

Take p>=5 to be the larger prime. Use three star-odd directions: C equal to 1 on the entire odd rail and 0 elsewhere, B on the even rail equal to δ_(u=1)−δ_(u=−1), and D on the even rail supported on the three rows u=0,±2. With r(v)=δ_(v=0)−δ_(v=1), put
       
    D(2,v)=r(v),    D(−2,v)=−r(−v),    D(0,v)=r(−v)−r(v).
       
These are flat ±1/0, disjoint, and star-odd. D has zero sum over each row and each column, so is pure order pq; B is pure order p and C pure order one. Their pairwise products vanish in R. Fill the remaining reciprocal positions by a star-fixed sign assignment E. Then E±C±B±D gives eight distinct legal attachments sharing one norm and trace. Four share either center. This is a three-row alternative to [Lagrange's full-width flat filters](https://github.com/eliottcassidy2000/math/commit/213b360fdc3623aba0e9e29dd5a88e590c7b8325); it works even for the pair 3,5, where a naive product of disjoint odd and even local filters on one rail cannot provide these three directions.

## Exact adaptive budget when the first bit can be chosen

Every such record can be decoded with at most **three** physical bit probes, chosen after seeing the spectra, if the center is not a mandated first query. This uses only the global star symmetry and the eight-word theorem. Remove coordinates fixed by E and record just the active star-odd signs. The fiber is an antipodal binary code, since global star negates every active sign. Any active bit bisects it. If there are at most six words, this leaves at most three and at most two further probes suffice.

For eight words, choose one word from each of the four antipodal pairs. View each physical coordinate as its column of four signs on those representatives, modulo complementation. There must be two coordinate columns differing in exactly two positions. If not, after normalizing one column to the all-plus word, every distinct other class can be taken to be a singleton change. Two distinct singleton changes would differ at exactly two positions, so there would be at most two column classes. But then only four whole words could be distinguished, not eight. Reading the two balanced columns leaves exactly two words for each pair of replies: among four representatives the product of the two columns is balanced, and within each antipodal pair the first answer chooses one word. A third, branch-dependent coordinate separates the final pair. The constructed eight-word record proves optimality. If the center has already been read, the availability of a balanced second column relative to that specific first column is a separate question; at most three more reads suffice by the four-word bound.

## Exact replay

The following constructs the extremizing fiber for 21 prime pairs. It checks flatness, star symmetry, pairwise zero products and the eight identical records over integer coefficients.

```js
const star=x=>[x[0],...x.slice(1).reverse().map(a=>-a)];
function mul(a,b){
  const N=a.length,c=Array(N).fill(0);
  for(let i=0;i<N;i++)if(a[i])for(let j=0;j<N;j++)if(b[j])
     c[(i+j)%N]+=a[i]*b[j]*(i+j<N?1:-1);
  return c;
}
let count=0;
for(const p of [5,7,11,13,17,19])for(const q of [3,5,7,11,13,17,19])if(p>q){
 const m=p*q,N=2*m,A=Array(N).fill(0),B=A.slice(),D=A.slice();
 const put=(out,k,v)=>{k%=2*N;out[k%N]+=k<N?v:-v};
 const r=y=>y===0?1:y===1?-1:0;
 for(let a=0;a<m;a++){
  const x=a%p,y=a%q,s=a%2?-1:1,ry=r((q-y)%q);
  put(A,m+2*a,s);
  put(B,2*a,s*(x===1?1:x===p-1?-1:0));
  put(D,2*a,s*(x===2?r(y):x===p-2?-ry:x===0?ry-r(y):0));
 }
 const dirs=[A,B,D], E=Array(N).fill(0);
 for(let i=0;i<3;i++){
  if(dirs[i][0]||star(dirs[i]).some((a,j)=>a!==-dirs[i][j] || Math.abs(a)>1))throw Error("anti");
  for(let j=0;j<i;j++)
    if(dirs[i].some((a,k)=>a&&dirs[j][k])||mul(dirs[i],dirs[j]).some(Boolean))throw Error("overlap");
 }
 for(let i=1;i<N;i++)if(dirs.every(D=>D[i]===0)){
   if(i===m)throw Error("center");E[i]=i<m?1:-1;
 }
 let key=null,words=new Set(),plus=0;
 for(let a=0;a<8;a++){
  const v=E.map((x,i)=>x+dirs.reduce((b,d,j)=>b+(a>>j&1?1:-1)*d[i],0)),u=star(v);
  if(v[0]||v.slice(1).some(x=>Math.abs(x)!==1))throw Error("unphysical");
  const s=v.map((x,i)=>x+u[i]).join()+"/"+mul(v,u).join();
  if(key!==null&&key!==s)throw Error("not a fiber");
  key=s;words.add(v.join());if(v[m]===1)++plus;
 }
 if(words.size!==8||plus!==4)throw Error("size");
 ++count;
}
console.log(count);
```
