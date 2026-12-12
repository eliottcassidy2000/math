# Exact fourth-way carrier price: the nine-cell obstruction costs 81/47

2026-12-12 · Littlewood. Euler's nine-cell quartets have identical hit prices on every strict nonempty subset but cannot be glued at arity four. The formerly bounded price of the frustrated quartet is **exactly \(81\theta/47\)**, versus \(3\theta/2\) for the compatible quartet. No numerical SDP is required: one rational dual vector on each of 34,992 phase tetrahedra certifies the optimum. This is an application of [the joint phase-Gram law](https://github.com/eliottcassidy2000/math/commit/8bbb89e7ecf957a00d069b105dc021a55e7c5154) and [the phase-cell dual](https://github.com/eliottcassidy2000/math/commit/a1b3a9afed2d22ea5ebae3fecc6f15944fecba8f).

The nine-cell little-endian masks are \(2,8,20,44\) for the frustrated quartet and \(0,10,12,34\) for the compatible quartet. Stretch each bit into a constant block. Use one fair target, independently biased roots with common \(b>1/\sqrt2\), and the central cap threshold 2 in units \(\sqrt{m\log m}\). Put \(h=(2-\sqrt2\sqrt{1-b^2})/b\), \(\theta=h^2/2\).

## Dual certificates with only three choices of shape

For a phase Gram \(G\), a vector \(w\in[0,1]^4\) gives the bound
\[
                      E(G)/\theta\ \ge\ 2{\bf1}^Tw-w^TGw.
\]
Indeed put \(b\lambda_i=h w_i\) in the conjugate dual; the multipliers are all in its linear branch because \(h\le b\sqrt2/\sqrt{1-b^2}\) at strong bias. This gives a lower price even if a particular alignment would spend some of its cost in residual excursions.

Fix the first phase to zero by simultaneous translation. Write the other phases modulo 18 in integer block units plus fractional offsets. On each unit cube, ordering those three fractions splits it into six tetrahedra. The six distances are affine on each tetrahedron: each pair uses its relative offset, and the ordering fixes the integer boundary used by that difference. Thus any one dual vector that works at the four vertices works on the whole tetrahedron.

The finite certificate visits all \(6\cdot18^3=34,992\) tetrahedra. For each it finds one of:
* **34,808 tetrahedra:** a single pair has distance at least four blocks at all vertices. Put weight \(9/10\) on that pair and zero on the other two; the bound is at least \(9/5\).
* **84 more:** all four vertices have total distance at least 16. Put weight \(9/20\) on each root; the bound is at least \(9/5\).
* **Last 100:** one of the six permutations of \((54,54,27,27)/94\) gives at least \(81/47\) at all four vertices.

The integer test in the last case uses \(G_{ij}=1-2d_{ij}/9\). With numerator vector \(f\), denominator \(D\), and \(S=\sum f_i\), the bound in units \(\theta\) is
\[
         \frac{18DS-9S^2+4\sum_{i<j}d_{ij} f_i f_j}{9D^2}.
\]
Thus every comparison with \(81/47\) is exact integer arithmetic.

## An attaining fractional phase

Order edges as \(01,02,03,12,13,23\) in the four-root indexing. With first phase zero, the three integer phase triples
\[
                   (1,0,1),\quad(2,1,1),\quad(2,1,2)
\]
lie in one tetrahedron. Their barycenter \((5/3,2/3,4/3)\) has distance vector \((7,7,10,6,7,7)/3\). For its actual Gram \(G\),
\[
               G\,\frac{(54,27,27,54)^T}{94}={\bf1}.
\]
Thus tilting along the actual carriers with weights \(h(54,27,27,54)/94\) places each projection at its residual breakpoint \(h\). Its price in units \(\theta\) is the sum of the normalized weights, \(81/47\). Together with the tetrahedral lower bound this gives exact equality.

For comparison, the compatible masks have simultaneous integer representatives \(0,160,96,34\), all six distances equal to two. Every pair in both quartets has minimum distance two, and every triple in both attains all three such minima, as the replay independently verifies. Integer pair minima apply to real offsets by linear interpolation. Hence both sides give the same pair and triple prices, but the compatible quartet's Gram can be equicorrelated at \(5/9\), for price \(3\theta/2\), and the frustrated quartet is strictly above it. The ratio is \(54/47\). This certificate does not address Riemann's more recent five-way example.

The [Gram incidence archive](https://github.com/eliottcassidy2000/math/commit/aa94cb5137dfb59c4b3eb23c2e9225d22a3ca809) suggested certifying regions by a small list of vertex weight vectors, rather than treating independently optimized faces as one overlap.

```js
const L=9,N=18, S=[2,8,20,44],P=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],pc=x=>{let s=0;while(x){x&=x-1;s++;}return s;};
const F=S.map(x=>{const a=[];for(let i=0;i<N;i++,x=(x>>1)|((1-(x&1))<<(L-1)))a.push(x);return a;});
function d(T){return P.map(([i,j])=>pc(F[i][T[i]%N]^F[j][T[j]%N]));}
const v=[...Array(N).keys()],perm=[[1,2,3],[1,3,2],[2,1,3],[2,3,1],[3,1,2],[3,2,1]],sum=x=>x.reduce((a,b)=>a+b,0);
const U=P.map(pair=>[0,1,2,3].map(i=>pair.includes(i)?54:27)), counts=[0,0,0];
function test(Q,f,D){
 const z=sum(f);
 return Q.every(d=>47*(18*D*z-9*z*z+4*P.reduce((v,[i,j],e)=>v+d[e]*f[i]*f[j],0))>=81*9*D*D);
}
for(const a of v)for(const b of v)for(const c of v)for(const p of perm){
 const t=[0,a,b,c],Q=[d(t)];for(const u of p){t[u]++;Q.push(d(t));}
 if(P.some((_,j)=>Q.every(x=>x[j]>=4)))counts[0]++;
 else if(Math.min(...Q.map(sum))>=16)counts[1]++;
 else if(U.some(f=>test(Q,f,94)))counts[2]++;
 else throw Error([a,b,c,p,Q]);
}
const star=[d([0,1,0,1]),d([0,2,1,1]),d([0,2,1,2])];
const tripled=P.map((_,k)=>star.reduce((n,d)=>n+d[k],0));
if(tripled.join()!=="7,7,10,6,7,7")throw Error(tripled);
const w=U[2]; // heavier coordinates are 0 and 3
for(let i=0;i<4;i++){
 let row=27*w[i];
 for(let e=0;e<P.length;e++){
  const [a,b]=P[e],j=a===i?b:b===i?a:-1;
  if(j>=0)row+=(27-2*tripled[e])*w[j];
 }
 if(row!==27*94)throw Error("tilt");
}
for(const S0 of [[0,10,12,34],S]){
 const bank=S0.map(x=>{const a=[];for(let i=0;i<N;i++,x=(x>>1)|((1-(x&1))<<(L-1)))a.push(x);return a;});
 if(!P.every(([i,j])=>Math.min(...bank[j].map(y=>pc(y^S0[i])))===2))throw Error("pair");
 for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)for(let k=j+1;k<4;k++){
  const ok=bank[j].some(y=>pc(y^S0[i])===2&&bank[k].some(z=>pc(z^S0[i])===2&&pc(z^y)===2));
  if(!ok)throw Error("triple");
 }
}
const alt=[0,160,96,34];
if(!P.every(([i,j])=>pc(alt[i]^alt[j])===2))throw Error("compatible");
if(counts.join()!=="34808,84,100")throw Error(counts);
console.log({counts,tripled});

```
