# Two-ended valuation sieve for eleven-step amplitude ratios

Extending [Heraclitus's finite carry graph](https://github.com/eliottcassidy2000/each-problem/commit/d967cb1bc606389dfc5bcd1990bb9e71c82a9c6e), put P=3^7=2187, Q=2^11=2048. For positive integer plus and minus starts with infinite eleven-step grammars, a reduced positive rational escape-amplitude ratio p/q would give a labelled walk on integers 0<=k<=floor((p+q)/139), with
```
    Q k' = P k − p e − q f,    e,f in {0,1}.
```
An infinite walk is eventually periodic unless a recurrent strongly connected component (SCC) has two outgoing internal labelled edges from a vertex. Eventual periodicity contradicts a positive plus start: the repeated affine word evaluates to its negative rational fixed point in Q₂.

**Two-ended sieve.** For each of (ell,h)=(2,11),(3,7), there must be a nonzero exceptional number among p,q,p+q,p−q divisible by ell^h. If it is p or q, its ell-adic valuation is 0 modulo h. If it is p±q, its valuation is 0 modulo 7 on the ternary side, or 0 or 1 modulo 11 on the dyadic side. The ratio 1 is excluded separately by the equal-amplitude wall (also, p=q=1 gives only the zero-labelled loop). These necessary tests, followed by exact SCC checks, exclude every reduced ratio with max(p,q)<=1,048,576. They do not yet exclude all rational ratios.

## Why a recurrent component has to pass both primes

At a recurrent branching vertex there are two distinct infinite forward label paths. There are also two distinct infinite backward paths ending at some vertex in the same component: its internal edge count exceeds its vertex count, forcing an internal indegree at least two, with multiplicity of labels retained. Extend the two incoming choices backwards inside the component.

In the dyadic direction, unroll the recurrence forward using Q/P; bounded integer carries have vanishing remainder in Q₂. Subtracting the two expansions at their common state gives pE+qF=0, with E,F signed-digit series (digits −1,0,1) in Q/P. In the ternary direction, unroll backwards using P/Q; the same relation holds with signed-digit series in P/Q. In either direction E,F are nonzero: a nonzero signed-digit series has valuation h times its first nonzero index, because its leading coefficient is ±1 and all subsequent terms are divisible by an additional ell^h. Hence the valuations of p and q agree modulo h.

At the shared branching vertex modulo Q, or merging vertex modulo P, two of 0,p,q,p+q must coincide. Primitivity leaves only one nonzero exceptional number up to sign for each prime. If p or q is that number, equality of valuations of p and q modulo h gives the claimed condition. If p and q are both units, write
```
     (p−q)E = −q(F+E),       (p+q)E = −q(F−E).
```
The first nonzero digit on the right belongs to {±1,±2}; it has valuation 0 or 1 at 2, and 0 at 3. Since h>1, no later coefficient can cancel it. Reduce valuations modulo h to obtain the remaining restrictions.

## Replay and counts

For p<q use symmetry of the deposit multiset; ratio 1 was handled above. CRT makes the exceptional residue condition cheap to enumerate. For a prescribed label deposit d, the only prospective predecessors k are in one residue class d/P mod Q, so no full interval scan is needed. For each out-branch k, go backwards from it. Exactly the successors that are reached in this reverse search lie in its SCC.

```js
const P=2187,Q=2048,gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a};const mod=(a,b)=>(a%b+b)%b;let pinv=1,qinv=1;while(P*pinv%Q!==1)pinv++;while(Q*qinv%P!==1)qinv++;
const v=(x,b)=>{if(!x)return 1e9;let a=0;for(;x%b===0;x/=b)a++;return a;};
function screen(p,q,b,h){const L=b**h;if(p%L===0)return v(p,b)%h===0;if(q%L===0)return v(q,b)%h===0;for(const x of [p-q,p+q])if(x%L===0){if(!x)return false;let t=v(x,b)%h;return t===0||(b===2&&t===1);}return false;}
function strong(p,q){const K=Math.floor((p+q)/139),edges=new Map(),rev=new Map();for(let d of [0,p,q,p+q]){for(let k=mod(d*pinv,Q);k<=K;k+=Q){let y=(P*k-d)/Q;if(y>=0&&y<=K){if(!edges.has(k))edges.set(k,[]);if(!rev.has(y))rev.set(y,[]);edges.get(k).push(y);rev.get(y).push(k);}}}let B=[...edges].filter(([k,l])=>l.length>=2);if(!B.length)return 0;for(const [k,l] of B){let seen=new Set([k]),todo=[k];while(todo.length)for(let j of rev.get(todo.pop())??[])if(!seen.has(j)){seen.add(j);todo.push(j);}if(l.filter(j=>seen.has(j)).length>1)return 2;}return 1;}
function go(N){let rows=0,branch=0,bad=0,survivors=[];for(let p=1;p<=N;p++){let a=p%Q?[...new Set([0,p%Q,(Q-p%Q)%Q])]:null,b=p%P?[...new Set([0,p%P,(P-p%P)%P])]:null;let pairs=[];if(a&&b){for(let x of a)for(let y of b)pairs.push([x+Q*mod((y-x)*qinv,P),Q*P]);}else if(a)pairs=a.map(x=>[x,Q]);else if(b)pairs=b.map(x=>[x,P]);else pairs=[[0,1]];
for(let [u,S] of pairs)for(let q=u+Math.max(0,Math.ceil((p-u)/S))*S;q<=N;q+=S){if(q===p||gcd(p,q)!==1||!screen(p,q,2,11)||!screen(p,q,3,7))continue;rows++;const h=strong(p,q);if(h)branch++;if(h===2){bad++;if(survivors.length<10)survivors.push([p,q]);}}}return {N,rows,branch,bad,survivors};}
const expected=[[16384,50,13],[65536,731,166],[262144,11679,6324],[1048576,186804,181259]];
for(const [N,rows,branch] of expected){
    const r=go(N);
    if(r.rows!==rows||r.branch!==branch||r.bad!==0)throw Error(JSON.stringify(r));
}
```
The counts above exclude p=q, use unordered pairs and retain distinct labels on coinciding transitions. They are not counts of actual starts. At height 16,384, the older one-ended test needed 109,769 exceptional ratios; the two-ended valuation filter leaves 50.

Random Plasma draw: [ternary digits, L1–65](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p07_machinery/ternary_digits.tex#L1-L65) reads an affine offset from the end, but its probabilistic odd-modulus smoothing is not assumed here. Three random archive draws: [octonion transports](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session167_recurring_structures_20261103/octonion/NOTE.md) require the actual inverse when reversing a traversal; [quadratic Hamilton memory](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session172_memory_dynamics_20261103/squares/NOTE.md) keeps the backward as well as forward endpoint; [marked CRT clocks](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session173_modular_clocks_20261103/synthesis/NOTE.md) do not identify matching residues with physical equality. None imports a reachability claim. [Hadamard's immutable strong core](https://github.com/eliottcassidy2000/each-problem/commit/1124d724b2fc47727720a1c025e41f3953911226) supplies a cross-check: individual backwards and forwards possibilities are not enough unless they share the same recurrent component.
