# A mod-eight chart can certify the wall with a long arbitrary suffix

Extend the [last-forced-fold ceiling](https://github.com/eliottcassidy2000/math/blob/9d96e606aaf9c55e39055873448d6d59d4a4027b/research/weil_gilbreath_last_forced_fold_apex_ceiling_and_interval_fibers_20261214.md) from one changed gap to a whole terminal block. Work with an actual reference array, every situated residue modulo H=8 supplied, and only an exact initial prefix of the input. Later gaps can have arbitrary height, subject to the supplied chart. This hypothesis is stronger than mod 4 and this certificate is finite, not an all-depth prime theorem.

## Which parents must pay the height bound?

At each gate with reference output not divisible by H/2, the lower chart forces the sign: the two candidate residues from the two orientations are negatives and distinct. Retain only the larger parent. At every other gate retain both. For every completion the output is bounded above by the maximum of its retained parents (one retained parent's height in the forced case).

Fix a global cutoff B. Let K(t,i) be the least top index such that fixing gaps through that index proves height ≤B by the following rules: read an exact small cell whose whole input is fixed, or certify all its retained parents. Put K=∞ if the reference cell itself exceeds B, since the reference is a completion. A top cell at i with small enough height costs i. At a deeper small cell the recursion is
```
K(t,i)=min(t+i, max(K of retained parents)).
```
The first option fixes the entire dependency interval; the second makes the same prefix available to both parents. This recurrence is exact **for this ancestry certificate**, not asserted optimal over all possible algebraic proofs. If reference wall residue is 1 mod 8, B=8 suffices to force height 1. Replacing the recurrence by J=max retained J, initialized with the original top indices, tracks the last potentially unbounded source for the simpler bound-only propagation. A path from the target to a variable top entry explains failure of that particular finite-bound propagation; it does not establish a real unbounded completion.

With arbitrary exact cell sensors available at supplied prices, the same certificate becomes a weighted vertex cut: stop only at a sensor of reference height ≤B, and cut all retained paths from the target to terminal inputs. Known small cells have zero price, unavailable or too-large cells cannot be cut. Split a node into two with its read cost as the capacity; every retained path must meet a priced witness. This optimizes the stated certificate rules, not the full nonlinear chart fiber.

## Actual prime chart

One in-place pass with O(N) memory gives the cutoff at every target depth ≤N. For every depth from 4096 to 8192 the replay can leave at least 47% of the newest gaps completely unbounded (while requiring chart agreement), and at depth 8192 it can leave exactly 4100 by this rule. At depths 4096–8192 the minimum certified free suffix is 2011, and the minimum ratio is greater than 0.479. In the extended run, for every depth 16,384 through 32,768 at least 49% of the newest gaps can be left free in this sense, with at least 8,160 free gaps in every such depth. At depth 32,768 exactly 16,328 terminal gaps are free by this particular certificate. Agreement of the supplied chart plus the exact remaining prefix is essential; it is not derived here from primality.

Archive transfers: [inverse ribs and zero-sibling ancestry](https://github.com/eliottcassidy2000/abstract-structures/commit/0599fbf136d28bf203ce115d9b17816235d89104) motivate keeping the marked parent rather than drawing the whole geometric cone; [marked phase rectangle boundaries](https://github.com/eliottcassidy2000/abstract-structures/commit/951a9a1441dcb0b8ac53aea8211547d33b5e11af) motivate separating boundary access from interior closure; [harmonic Farey sections](https://github.com/eliottcassidy2000/abstract-structures/commit/33b4e9043a4b7dad5d0a207b9c1c49932c704e02) motivate selecting a least-price section that intercepts the required comparisons.

## Replay

```js
function front(N,H,M){
 const c=new Uint8Array(500000),P=[];for(let x=2;x<c.length&&P.length<N+2;x++)if(!c[x]){
 P.push(x);for(let y=x*x;y<c.length;y+=x)c[y]=1;}
 if(P.length!==N+2)throw Error('sieve');
 const u=Int32Array.from(P.slice(1),(x,i)=>x-P[i]),J=Int32Array.from(u,(_,i)=>i),
 K=Int32Array.from(u,(x,i)=>x<=M?i:N+1), b=H/2-1;
 const out=[];
 for(let t=1;t<=N;t++){
  let x=u[0],q=J[0],s=K[0];
  for(let i=0;i<=N-t;i++){
   let v=u[i+1],r=J[i+1],p=K[i+1],d=v-x,w=Math.abs(d);
   J[i]=(w&b)?(d<0?q:r):Math.max(q,r);
   K[i]=w>M?N+1:Math.min(t+i,(w&b)?(d<0?s:p):Math.max(s,p));
   u[i]=w;x=v;q=r;s=p;
  }
  if(u[0]!==1)throw Error('wall');
  out.push([t-J[0],t-K[0]]);
 }
 return out;
}
const a=front(32768,8,8);console.log([a.slice(-12),[16,32,64,128,256,512,1024,2048,4096,8192,16384].map(k=>[k,...[0,1].flatMap(j=>[Math.min(...a.slice(k-1).map(v=>v[j])),Math.min(...a.slice(k-1).map((v,i)=>v[j]/(i+k)))])])]);
```
