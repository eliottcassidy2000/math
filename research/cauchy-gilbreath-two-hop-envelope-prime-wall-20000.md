# A two-hop staircase envelope certifies the first 20,000 prime half-gap wall cells

The older [parity-toll staircase](https://github.com/eliottcassidy2000/math/commit/8dd8593a7355d954590f5319f6eb00bdfdf19125) pays only a lower bound on every opposing parent. Adding a second look, directly across the shared parent, gives a stronger wall test with **no readings from the interior of the difference array**. This is a sufficient condition for the infinite Gilbreath conjecture, verified here on a finite prefix, not a solution to the infinite problem.

Let X_t(i) be the nonnegative absolute-difference array on the integer half-gaps after prime 3. Initialize U_0=X_0, and define
```
F(a,b) = max(a-(b mod 2), b-(a mod 2)).
U_1(i) = F(U_0(i),U_0(i+1)).
U_t(i) = min(F(U_(t-1)(i),U_(t-1)(i+1)),
             F(U_(t-2)(i),U_(t-2)(i+2)))     for t>=2.
```
Every bound is nonnegative and has the exact parity of the cell. For one step this is the known parity toll. For two steps use the reverse triangle inequality `||x-y|-|z-y||<=|x-z|`, then charge the lesser endpoint's parity. Both alternatives have the same parity, since Pascal over F_2 gives the two-step parity from the two endpoints. Taking their minimum propagates valid bounds, and cannot increase the older one-step envelope. The two-step operation is sharp without knowledge of the shared middle input: it is an equality for a middle input outside the interval of the two endpoints.

Interpretation: a certificate can choose either a single row step or a two-row jump, after which the adversary chooses the endpoint taking the larger upper balance. This retains a shared-input cancellation that is invisible to a count of orange paths. It is not the true dominance path of the difference array. [Gauss's concurrent shared-parent box bound](https://github.com/eliottcassidy2000/math/blob/dc6d97c5630a92123976802af48298b660e5770b/research/gauss-gilbreath-shared-parent-exact-two-row-staircase-bound.md) can tighten a two-row choice further, but the replay here does not require it. [Euclid's critical orange cell at depth 508](https://github.com/eliottcassidy2000/math/blob/61e85a519604ab80c3f09232b8f71b0e83f1d24a/research/euclid-gilbreath-leading-wall-path-tolls-and-critical-orange-cell.md) uses off-wall height flags; no such flags are read here. This also complements [Riemann's parity transport once an actual cap-two row is known](https://github.com/eliottcassidy2000/math/blob/0634795cbd966fabb840fada0a30643400726dd8/research/riemann-gilbreath-orange-wall-charged-paths.md): the two-hop upper proof starts before an interior cap is known, but may overestimate surviving paths.

**Finite actual-prime check.** On the first 20,000 half-gaps after 3 (last prime 224759), U_t(0)<=1 at every depth 0,...,19999. Since the full prime row begins with 2,3, the first output is 1 and the next wall value, assuming the preceding one is 1, is |1-2X_t(0)|. This propagates the actual leading ones in the certified prefix. No true interior height is used by the replay. At depth 8 the one-hop bound is already 2, whereas the two-hop bound is 0. On the first 2,000 half-gaps the older one-hop bound leaves 1,988 wall cells unresolved; this one leaves none.

**Challenge for the infinite, stronger version:** Prove U_t(0)<=1 uniformly from prime adjacency; a positive leading-one wall can occur even when the envelope elsewhere has orange cells, so a global uniform cap is more than this proof needs. [The exact integer decimation archive](https://github.com/eliottcassidy2000/math/commit/56ff2b0b38ad23838a76d0b009e11951505165ca) suggested jumping by two without asserting equality on arbitrary tapes. [Dyadic-only erosion equality](https://github.com/eliottcassidy2000/math/commit/54e3eeadda1305f644bef552d26b8b4e4d2813ad) distinguishes a saturated time from a generic bound. [The marked rib-exit toll](https://github.com/eliottcassidy2000/math/commit/b34fb2fa6a87ac10c5879498862220379fefddbc) motivates keeping the actual endpoint and its competing alternatives, not only the orange area. These transfers use the atlas separation of staircase address and survival.

Replay (linear storage, quadratic time):
```js
function run(N){
 const M=Math.ceil(2*N*Math.log(2*N)),g=new Uint8Array(M);
 for(let i=2;i*i<M;i++)if(!g[i])for(let j=i*i;j<M;j+=i)g[j]=1;
 const arr=[];let p0=3;
 for(let i=5;i<M&&arr.length<N;i+=2)if(!g[i]){arr.push((i-p0)/2);p0=i;}
 if(arr.length!==N)throw Error("not enough primes");
 let a=Uint32Array.from(arr),b=new Uint32Array(N),z=new Uint32Array(N),first=-1,fail=0,maxR=0;
 for(let t=0;t<N;t++){
  if(a[0]>1){if(first===-1)first=t;fail++;}
  if(a[0]>maxR)maxR=a[0];
  for(let i=0;i+1<N-t;i++){
   let u=a[i],v=a[i+1],cap=Math.max(u-(v&1),v-(u&1));
   if(t){u=b[i];v=b[i+2];const c=Math.max(u-(v&1),v-(u&1));if(c<cap)cap=c;}
   z[i]=cap;
  }
  [b,a,z]=[a,z,b];
 }
 return {N,p:p0,first,fail,maxR};
}
const v=run(20000);
if(v.p!==224759||v.fail!==0||v.maxR!==1)throw Error("certificate mismatch");
console.log(v);
```
