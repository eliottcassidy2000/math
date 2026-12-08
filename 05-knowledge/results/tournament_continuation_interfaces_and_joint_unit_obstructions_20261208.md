# What the constructions share: keep what the next move can read

December 8, 2026. A continuation-based rule for compressing marked boards, two sharp five-vertex tests, and a divisibility obstruction to independent unit edits.

The useful recurring move is not finding the same integer twice. It is finding **two configurations indistinguishable under the old reads, but separated by a new legal operation**. Then preserve just the distinguishing mark until the operation that needs it. This accounts for the [39/40/41 center](https://github.com/eliottcassidy2000/math/blob/13372faf1dd78f8c7d82e5d415b2c7269a4bf2f3/05-knowledge/results/chess_39_aliquot_40_marked_41_binary_grid_20261208.md), the [63 signed boundary correction](https://github.com/eliottcassidy2000/math/blob/0a32dff4df9f15d172daff7b708d64a62ace7bf2/05-knowledge/results/chanpak_six_slots_and_63_signed_path_bijections_20261208.md), and the [two order-three readings of 1009](https://github.com/eliottcassidy2000/math/blob/d43e3f9dd139013d75044d82bd2e086635b9e31b/05-knowledge/results/marked_1009_two_order_three_actions_20261208.md). The setting is related to the philosophy of [graph connection matrices](https://arxiv.org/abs/math/0404468), but the interface below counts directed spanning runs, not graph homomorphisms.

## 1. An exact rule for information that can be discarded

Replace marked vertices \(v_1,\ldots,v_d\) by nonempty tournaments \(M_1,\ldots,M_d\), uniformly connected at each port (between any two modules, use the single orientation of the original edge). Every Hamiltonian path collapses to an exterior word: each maximal visit to a module is read as one occurrence of its port symbol. Let \(A_{\mathbf r}\) count exterior words with \(r_j\) occurrences of port \(j\). Let \(P_r(M)\) be the number of **ordered** lists of \(r\) nonempty directed paths partitioning all vertices of \(M\). Then exactly
\[
 H(M_1,\ldots,M_d)
 =\sum_{\mathbf r} A_{\mathbf r}\prod_{j=1}^d P_{r_j}(M_j).
\]
This is a bijection: keep the exterior word and fill its visits in order from an internal path cover; compressing recovers both. Uniform contacts are the hypothesis that makes the two choices independent.

For a transitive chain \(L_k\), \(P_r(L_k)=r!\,{k\brace r}\): assign the \(k\) sites surjectively to \(r\) visits, then spell each sublist in increasing order. The chain-probe matrix in \(k,r\) is triangular with diagonal \(k!\). Thus two marked boards have equal Hamiltonian-path totals under **all uniform fillings if and only if their entire run tensors agree**. In fact, testing chain sizes up to \(N\) separately in each slot recovers all coefficients with each \(r_i\le N\). Keep ordered exterior words if the later operation edits individual contacts; keep the numerical tensor if it only replaces uniform modules. There is no single optimal compression without specifying the allowed continuation.

**When does the exact tensor have a bounded range?** It is finitely supported iff the tournament on the marked ports is acyclic. If so, a segment of marked symbols between unmarked vertices cannot repeat a port; each port has at most one visit per gap. If the marks contain a directed cycle, take any Hamiltonian path of the base board and replace the occurrence of a cycle vertex by arbitrarily many laps of that marked cycle, returning to its starting symbol. The outside path stays valid, and sufficiently large fillings realize these skeletons. So three cyclic ports are the first genuine infinite-run interface. Nevertheless its generating series \(\sum A_{\mathbf r}\mathbf x^{\mathbf r}\) is rational: a finite walker remembers its last symbol and which ordinary (and at-least-once marked) vertices it has used, weights each port occurrence by \(x_j\), and accepts when every required vertex was visited. The zero-degree transitions consume ordinary vertices, so the matrix walk sum is well defined as a formal series. Finite recursion and a finite list of moments are different promises.

## 2. The smallest independent-port counterfeit discovered by the replay

Mark vertices 0 and 1 on the two five-vertex tournaments with outgoing masks
\[
 U=(24,25,3,20,4),\qquad V=(4,25,10,17,5).
\]
The relation \(1\to0\) is the same, and both boards have 11 paths. The exact two-port run tensors are
\[
 A^U=\begin{pmatrix}11&6\\6&3\end{pmatrix},
 \qquad A^V=\begin{pmatrix}11&6\\6&4\end{pmatrix};
\]
indices start at one and all other entries are zero. Both have the same one-port response under **every** filling, not merely the same count at the current size. In either port, a chain produces \(6\cdot2^k-1\), the same signed rail already familiar from the six-slot charts. But activating both separates the two boards: two sites in each port give **47 and 51**.

This is literally one new joint exterior word in the ledger, hence for arbitrary internal tournaments the numerical difference is exactly \(P_2(M_0)P_2(M_1)\). Writing \(X=2^k,Y=2^\ell\) for chains, the two counts are
\[
 3XY-1,\qquad 4XY-2X-2Y+3,
 \qquad \Delta=(X-2)(Y-2).
\]
Each old reading erases a whole factor. The first jointly activated comparison is +4, not +2. The fixed-spine enumeration finds no such witness at orders three or four even just for the double-clone test with the same marked comparison and matched complete singleton profiles (at those orders each one-port profile has at most two visits).

**The general obstruction.** Let \(\Delta H_M(S)\) be the difference between two marked boards when the ports in \(S\) are filled by designated modules \(M_j\) and the others are untouched singletons. The highest mixed difference is
\[
 \sum_{S\subseteq[d]}(-1)^{d-|S|}\Delta H_M(S)
=\sum_{\mathbf r}\Delta A_{\mathbf r}
   \prod_{j=1}^d\big(P_{r_j}(M_j)-[r_j=1]\big).
\]
For transitive-chain fillings, \(P_1=1\) so every term with an \(r_j=1\) vanishes. For arbitrary **tournament** fillings, [Rédei’s theorem](https://arxiv.org/abs/2307.05569) gives \(P_1(M_j)-1\) even; for \(r_j\ge2\) the orderings act freely, so \(P_{r_j}(M_j)\) is divisible by \(r_j!\), in particular by two. Hence the highest mixed difference is always a multiple of \(2^d\) in either case. In particular, if all proper-subset differences are zero, the full difference cannot be \(\pm2\) with two or more independent ports. For two-site chains the exact pure joint number is \(2^d\Delta A_{(2,\ldots,2)}\).

This is a real restriction for the Chan–Pak plan: a unit edit cannot be a completely hidden two-port interaction within this uniform gluing architecture. It must expose an earlier channel, or break an independence assumption (overlapping slots, a handoff, or a comparison that distinguishes clone vertices). This is not an obstruction to all constructions.

## 3. A second five-vertex counterfeit: all flips plus the single deletions still miss the joint choice

Marks are the disjoint contacts 01 and 23, initially pointing forward. For the five-vertex boards
\[
 (30,12,24,0,10)\quad\text{and}\quad(30,24,10,0,12)
\]
the counts under neither flip, first, second, both are \((3,5,5,9)\) on both sides. Deleting either single marked arc from the initial board leaves two in each case. But deleting both leaves **1 versus 2**. Equivalently the original joint occupied cell has **0 versus 1** paths. The replay finds no four-site example for these disjoint marks.

The linear algebra explains why. For one contact an exterior path has three statuses: absent, forward, reverse. The two flip settings are the rows \((1,1,0),(1,0,1)\), blind along \((1,-1,-1)\); the deleted setting adds \((1,0,0)\) and makes the readings invertible. For independent marked contacts the measurement matrix tensorizes. \(d\) flips alone recover a \(2^d\)-dimensional projection of the \(3^d\) entries. This is not a defect of arbitrary fictitious arrays: actual tournaments already span the full space. On a three-site transitive block with one marked edge take its endpoints separated in the order, the reversed order, or consecutive. The status vectors are \((1,0,2),(1,2,0),(0,1,1)\), which are independent. Ordered joins tensor these witnesses. Thus \(3^d\) independent linear readings are necessary on that span; no assertion about lower bounds for every nonlinear identification algorithm is intended.

## 4. A construction method, not a collection of analogies

1. **Choose the continuation first.** A count can be the end of one question and the wrong input to the next. Specify which marks may be flipped, deleted, re-centered or filled.
2. **Keep addresses up to equality under those continuations.** Full words give actual bijections; run counts suffice for uniform filling; joint contacts are needed for a joint filter. On 1009 the period alone forgets fixed paths, and that changes the action.
3. **Look in the space the old tests miss.** Design a pair with zero old responses, then probe for the first nonzero mixed coefficient. This turns a suggestive coincidence into a targeted construction or obstruction.
4. **Check the cost of the new degree of freedom.** An ordered pair of visits has a free swap; two independent swaps enforce a factor of four. The smallest legal edit may therefore require sharing a contact, not finding two more independent knobs.

The forest: what matters is not how much information a board stores, but which distinctions it can carry unchanged through a legal operation, and the first operation that makes a previously invisible difference count.

## Exact replay (JavaScript)

```js
function H(r){
 const n=r.length,F=(1<<n)-1,t=new Int32Array((F+1)*n);
 for(let i=0;i<n;i++)t[(1<<i)*n+i]=1;
 for(let s=1;s<=F;s++)for(let b=s;b;b&=b-1){
  const i=31-Math.clz32(b&-b),v=t[s*n+i];if(!v)continue;
  for(let z=r[i]&~s;z;z&=z-1){const a=z&-z;t[(s|a)*n+31-Math.clz32(a)]+=v;}
 }
 let h=0;for(let i=0;i<n;i++)h+=t[F*n+i];return h;
}
const add=(x,o)=>[...x.map((b,j)=>b|((o>>j&1?0:1)<<x.length)),o];

function clone(r,k){
 const out=[...r];
 const C=((1<<k)-1)<<8;for(let i=0;i<8;i++)if(!(30>>i&1))out[i]|=C;
 for(let j=0;j<k;j++)out.push(30|(C&~((1<<(9+j))-1)));
 return out;
}
const flip=(r,i,j)=>{r[i]^=1<<j;r[j]^=1<<i;};



function* boards(n){
 const e=[];for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)e.push([i,j]);
 const R=Array.from({length:n},(_,i)=>((1<<n)-1)^((1<<(i+1))-1));
 yield [...R];
 for(let z=1;z<1<<e.length;z++){flip(R,...e[31-Math.clz32(z&-z)]);yield [...R];}
}
function markDelete(r,ed){const s=[...r];for(const [u,v] of ed){s[u]&=~(1<<v);s[v]&=~(1<<u);}return H(s);}
function grow(r,K){
 const sites=r.flatMap((_,j)=>Array(K[j]??1).fill(j));
 return sites.map((x,i)=>sites.reduce((a,y,j)=>a|((x===y?(j>i):((r[x]>>y)&1))<<j),0));
}
function relabel(r, v){
 return v.map(i=>v.reduce((s,j,k)=>s|(((r[i]>>j)&1)<<k),0));
}

const eq=(a,b)=>{if(a.join()!==b.join())throw Error("verification failed");};
const U=[24,25,3,20,4], V=[4,25,10,17,5];
const L=[[0,0,0,0,0],[0,1,0,0,0],[0,1,2,0,0],[0,1,6,6,0],[0,1,14,36,24]];
function A(r){
 const a=Array.from({length:5},()=>Array(5).fill(0));
 for(let k=1;k<=4;k++)for(let l=1;l<=4;l++){
  let z=H(grow(r,{0:k,1:l}));
  for(let i=1;i<=k;i++)for(let j=1;j<=l;j++)if(i!==k||j!==l)z-=a[i][j]*L[k][i]*L[l][j];
  a[k][l]=z/(L[k][k]*L[l][l]);
 }
 return a.slice(1).map(row=>row.slice(1));
}
eq(A(U),[[11,6,0,0],[6,3,0,0],[0,0,0,0],[0,0,0,0]]);
eq(A(V),[[11,6,0,0],[6,4,0,0],[0,0,0,0],[0,0,0,0]]);
for(let n=2;n<=4;n++){
 const seen=new Map();
 for(const r of boards(n))for(let a=0;a<n;a++)for(let b=0;b<n;b++)if(a!==b){
  const k=[H(r), H(grow(r,{[a]:2})),H(grow(r,{[b]:2})),r[a]>>b&1].join();
  const j=H(grow(r,{[a]:2,[b]:2}));
  if(seen.has(k))eq([j],[seen.get(k)]);else seen.set(k,j);
 }
}
function probe(x){
 const u=[0,1],v=[2,3],q=[...x],f=[H(q)];
 flip(q,...u);f.push(H(q));flip(q,...v);const z=H(q);flip(q,...u);f.push(H(q),z);
 return [...f,markDelete(x,[u]),markDelete(x,[v]),markDelete(x,[u,v])];
}
eq(probe([30,12,24,0,10]),[3,5,5,9,2,2,1]);
eq(probe([30,24,10,0,12]),[3,5,5,9,2,2,2]);
const seen=new Map();
for(const r of boards(4))for(const [i,j,k,l] of [[0,1,2,3],[0,2,1,3],[0,3,1,2]]){
 const u=(r[i]>>j&1)?[i,j]:[j,i],v=(r[k]>>l&1)?[k,l]:[l,k];
 const f=probe(relabel(r,[...u,...v])),q=f.slice(0,-1).join(),z=f.at(-1);
 if(seen.has(q))eq([z],[seen.get(q)]);else seen.set(q,z);
}
console.log({visits:[A(U),A(V)], contacts:[probe([30,12,24,0,10]),probe([30,24,10,0,12])]});
```
