# Even Mersenne clocks: affine orbits and a centered doubling equation

The [even-clock window census](https://github.com/eliottcassidy2000/abstract-structures/blob/e1e0d3c782f635cb9869b9c137a01cb7654b7cbe/concepts/local-update-global-read/even-mersenne-perfect-packings-balanced-windows.md) gives 48 perfect packings at 15 sites and 22,965 at 63. Modulo the same natural affine group as in the [odd-clock count](./tournament-odd-mersenne-rainbow-affine-orbits-and-centers.md), the counts are **3** and **47**. Exact orbit-size profiles:

    N=15:  3:1, 15:1, 30:1
    N=63:  3:1, 9:1, 21:1, 63:2, 126:3, 189:2, 252:2, 378:13, 756:22

Here size:number counts affine orbits, not unmarked graph isomorphism classes. The census uses the complete allowed pair system of one doubling clock.

## An all-length fixed-point reduction

A midpoint register for the progression of step 2^i is F_i(s). A packing fixed by physical doubling about zero satisfies F_i(s)=F_0(2^(−i)s). Substituting in the pair equation at i=1 yields
```
F_0(2t+1) + F_0(t) + F_0(t+1) = 1     for all t mod N.
```
Conversely any binary solution of this one equation yields a doubling-fixed perfect packing by defining the other layer masks by dilation: rescale the i=1 equation to obtain each other pair equation. Summing shows that the word has N/3 ones. Unlike the arbitrary-window criterion this is a single uniform local rule on a binary address graph (doubling and increment), without any multi-length window tests.

For m=4,6,8,10, the numbers of words fixed by doubling about zero are **4, 7, 59, 207**. The numbers also fixed by reflection through zero are **2, 5, 7, 39**. Their affine orbit counts are therefore **3, 6, 33, 123**, restricted to packings with some affine symmetry whose multiplier is +2. In fact any x↦2x+b has unique fixed center −b and conjugates by translation to pure doubling. If two pure-centered words are related by x↦±2^k x+b, the doubling factors act trivially. Both the source and the target commute with pure doubling, so the translation b must belong to their translation stabilizer: D T_b D^(-1) T_b^(-1)=T_b. It has no effect on the word. Only reflection can identify two different pure-centered words.

The two recursions below branch on one unsatisfied exact-one row, trying its possible unique ones and propagating. In the centered reducer some rows have a repeated coordinate; setting it to one correctly fails the row test if its multiplicity exceeds one.

```js
function census(m){const N=2**m-1,V=m*N,C=[],L=Array.from({length:V},()=>[]), S=new Map();
for(let i=0;i<m;i++)for(let s=0;s<N;s++){const p=(i+m-1)%m,e=[i*N+s,i*N+(s+2**i)%N,p*N+(s+2**p)%N];for(const v of e)L[v].push(C.length);C.push(e);}
const A=new Int8Array(V).fill(-1),trail=[];let nodes=0;
function set(v,z){if(A[v]>=0)return A[v]===z;A[v]=z;trail.push(v);
for(const c of L[v]){let one=0,u=[];for(const x of C[c]){if(A[x]===1)one++;if(A[x]<0)u.push(x);}
if(one>1||(!one&&!u.length))return false;
if(one){for(const x of u)if(!set(x,0))return false;}else if(u.length===1&&!set(u[0],1))return false;}return true;}
function rec(){nodes++;let U=null;for(const e of C){const u=e.filter(v=>A[v]<0);if(u.length&&(!U||u.length<U.length)){U=u;if(u.length===2)break;}}
if(U){for(const v of U){const h=trail.length;if(set(v,1))rec();while(trail.length>h)A[trail.pop()]=-1;}return;}
const key=Array.from(A.slice(0,N)).join(""), f=Array.from({length:N},(_,s)=>A[(m-1)*N+(s*(N+1)/2)%N]).join("");
if(S.has(key))throw Error("nonunique");
S.set(key,[key.at(-1)+key.slice(0,-1),key[0]+[...key.slice(1)].reverse().join(""),f]);}
rec();const seen=new Set(),hist={},orbits=[];for(const k of S.keys()){if(seen.has(k))continue;const q=[k];seen.add(k);for(const x of q){const nb=S.get(x);if(!nb)throw Error("coordinate");for(const y of nb)if(!seen.has(y)){seen.add(y);q.push(y);}}
hist[q.length]=(hist[q.length]||0)+1;orbits.push(q[0]);}return {states:S.size,nodes,nOrbit:orbits.length,hist};}
function centered(m){const N=2**m-1,L=Array.from({length:N},()=>[]),C=[];
for(let t=0;t<N;t++){const c=[t,(t+1)%N,(2*t+1)%N];for(const j of new Set(c))L[j].push(t);C.push(c);}
const A=new Int8Array(N).fill(-1), trail=[];let count=0,nodes=0,period={},reflection=0;
function set(v,z){if(A[v]>=0)return A[v]===z;A[v]=z;trail.push(v);for(const ci of L[v]){const c=C[ci];let on=0;const U=[];for(const j of c){if(A[j]===1)on++;if(A[j]<0)U.push(j);}if(on>1||(!on&&!U.length))return false;if(on){for(const j of U)if(!set(j,0))return false;}else if(U.length===1&&!set(U[0],1))return false;}return true;}
function rec(){nodes++;let U=null;for(const row of C){const u=row.filter(i=>A[i]<0);if(u.length&&(!U||u.length<U.length)){U=u;if(u.length===2)break;}}
if(!U){count++;if(A.every((x,j)=>x===A[(N-j)%N]))reflection++;for(let p=1;p<=N;p++)if(N%p===0&&A.every((a,j)=>a===A[(j+p)%N])){period[p]=(period[p]||0)+1;break;}return;}
for(const j of new Set(U)){const n=trail.length;if(set(j,1))rec();while(trail.length>n)A[trail.pop()]=-1;}}
rec();return {count,nodes,period,reflection};}
for (const m of [4,6]) console.log(m,census(m));
for (const m of [4,6,8,10]) console.log(m,centered(m));
```

The orbit walk in census uses translation, negation, and doubling, with the first layer as the key. Negation sends the step label to its negative as a directed step but keeps the unordered progression layer and reflects its midpoint, so the first layer transforms by s↦−s. Doubling maps the last layer into the first and transforms the midpoint by s↦2s. Thus the replay acts on physical layer coordinates, not just on order labels.
