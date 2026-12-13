# Eight boards, sevenfold Hamilton counts, and golden five-sheet monodromy

## 1. What the optimum eight can and cannot transport

[Lagrange's optimal eight-state orbit](https://github.com/eliottcassidy2000/math/commit/b7d86340f97f7462c21e2c2be9e7bdf8f086bb72) uses the projective action of PSL(2,7) on eight points. A board stabilizer on the seven finite points is the affine group of translations and square multipliers, of order 21. The eight labeled states have **equal** Hamilton-path counts. An honest operation on the paths comes from the stabilizer of one state, not from counting the seven other states.

Let H count ordinary directed Hamilton paths. Any automorphism group acts freely on these paths: fixing an ordered list of every vertex fixes every vertex. In particular, if Paley(7) is a module and all outside sites are fixed pointwise, **21 divides H**, for *every* choice of the outside tournament and its uniform contacts with the core. Moreover H is at least H(Paley(7))=189: contract the core, take any Hamilton path of the quotient, and replace its core vertex by any whole Hamilton path of the core. Thus H/7 has a forced factor 3 and is strictly above 3. The optimal-eight Paley core cannot give a prime quotient by any such extension. This uses no bound on the number of outside sites. It is not a restriction on extensions where the outside labels also move or do not see a uniform core.

## 2. Breaking the order-three symmetry gives literal prime pairs

For a seven-cycle-invariant core, let P_r count ordered covers of its vertices by r nonempty directed paths. A fixed-vertex extension determines b_r, the number of legal Hamilton run words with r occurrences of the contracted core. Choose the ordering of outside vertices and a subset of the gaps for core occurrences; retain the words whose adjacent arcs are legal. Compressing each maximal core run is bijective, so H/7 = sum b_r(P_r/7). Translation acts freely on all ordered covers.

Of the eight skew connection sets on Z/7, two are Paley and six are multipliers of the carousel D={1,2,3}. The normalized vectors (r=1,...,7) are
- Paley: (27,234,954,2160,2880,2160,720);
- carousel: (25,234,954,2160,2880,2160,720).

A check by subsets needs only h(S,j)=sum h(S−j,i) over arcs i→j with singleton seed 1, h(S)=sum_j h(S,j), and P(S,r)=sum over nonempty A⊆S of h(A)P(S−A,r−1), seeded by P(empty,0)=1. In particular the two cores differ by exactly 2b_1 in the quotient H/7, for **every** outside skeleton. The two cores D={1,2,3} and {1,2,4} differ by reversing exactly the one translation orbit of seven arcs of distance 3. With up to two fixed outside vertices the possible carousel quotients are only 25 and 309: the ≤3-vertex contracted skeleton is transitive or a 3-cycle, with (b_1,b_2)=(1,0) or (3,1).

Now number the core vertex of each skeleton 0 and orient all other comparisons in increasing order except the displayed reversals:
 
| Skeleton reversals | Nonzero ordered b-vector from r=1 | Prime p | 7p | Orders of literal lower, upper |
|---|---|---:|---:|---|
| 01,13 on four vertices | (5,2) | 593 | 4151 | 8,10 |
| 03 on four vertices | (5,3) | 827 | 5789 | 9,10 |
| 03,04 on five vertices | (11,17,4) | 8069 | 56483 | 10,11 |

For example the first uses 5·25+2·234, rather than the Paley quotient 5·27+2·234=603. The replay gives independent ordinary Hamilton-count tournaments at the primes, recognizes primes by trial division, and checks the literal enlarged tournaments by subset DP. These are paired prime witnesses, not a single-arc switch, a universal prime selector, or a proof of Chan–Pak. Compare [the prior affine sevenfold rail](https://github.com/eliottcassidy2000/math/commit/acd0a9d8bd7e05640060f71fb3bcaa4c2208c162) and [five-tetrahedron overlap](https://github.com/eliottcassidy2000/math/commit/7791068123b5fb34908973aea8fd6bea1d619a7d).

## 3. A same-trace infinite golden lift of Alexander's commutator tree

[Hatcher, pp. 169–171](https://math.uchicago.edu/~farb/algtop2023/Hatcher.pdf#page=90), describes the classical exterior group by a binary tree of free generators g_w with g_w=[g_w0,g_w1]. The abelianization is zero. Thus every action on at most four sheets is trivial since S4 is solvable. A five-sheet action has perfect image inside A5; all proper subgroups of A5 are solvable, so a nonidentity image is all of A5. A five-cycle at the root guarantees transitivity and yields a connected cover. This is consistent with [Riebe's A5 representation](https://digitalcommons.usu.edu/etd/6821/) and Shannon's Slack finite-perfect-quotient observation; no novelty is claimed for mere existence.

The two A5 conjugacy classes (5A, 5B) of 5-cycles give traces φ and 1−φ in the real rotation representation of the icosahedron, since 1+2cos(2π/5)=φ and 1+2cos(4π/5)=1−φ; [Nash on Klein's icosahedral quintic](https://doi.org/10.1016/j.exmath.2013.09.003). For a fixed g in either class, among ordered pairs (a,b) of 5-cycles with [a,b]=g, **exactly 10 exist, and all have a,b in the class of g**. One witness for g=(01234) is a=[2,0,4,1,3], b=[2,4,3,1,0] in one-line notation, composing from right to left. The replay enumerates the 60 even permutations, separates conjugacy via the orbit of g, and checks all 3600 pairs per class representative; odd conjugation exchanges 5A and 5B. Unrestricted pair counts by type 1,2,3,5A,5B are 300,32,63,65,65 as independent cross-checks.

Thus the root and every descendant can have the *same* golden trace. Through depth d the number of restrictions, with a fixed labeled root and all generators in its class, is 10^(2^d−1), and each extends indefinitely. The root centralizer acts freely on the 10 local choices (a nontrivial power of g has the same centralizer C5, and a,b cannot both commute there), giving two local orbits of size five. In particular there is no conjugation-equivariant deterministic choice of children from an unmarked g alone. An odd change of sheet labels interchanges the two golden traces, so the trace distinction uses an oriented labeling, not the bare unoriented five-sheet cover.

The [archived solvable golden quintics](https://github.com/eliottcassidy2000/math/commit/69fa13d48790a5aab607075e98043ef0e118b217) have the affine Galois group C5⋊C4, the normalizer in S5 of a five-cycle subgroup. Its even part is D10. Both groups are solvable, so no nontrivial Alexander-exterior monodromy can remain in either; the golden trace alone cannot tell which transport is possible. This is an exact distinction from the non-solvable icosahedral quintic case and does not imply the archived Hecke GRH target. A single finite tournament also cannot realize the A5 transport by automorphisms: an involution would reverse its swapped pair. The dictionary distinguishes sheet action, orbit of relabeled boards, and action on Hamilton lists of one board.

## Replay

Paste into Node.js or save this block as a JS file. Reversals are listed relative to increasing order.
```js

function edges(n){let E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);return E;}
function H(n,E,t){let A=new Int32Array((1<<n)*n),M=new Uint32Array(n);E.forEach(([i,j],b)=>Math.floor(t/2**b)%2?M[i]|=1<<j:M[j]|=1<<i);for(let i=0;i<n;i++)A[(1<<i)*n+i]=1;
for(let s=1;s<1<<n;s++)for(let b=s;b;b&=b-1){let j=31-Math.clz32(b&-b),r=s^(b&-b);if(!r)continue;let z=0;for(let d=M[j]&r;d;d&=d-1)z+=A[r*n+31-Math.clz32(d&-d)];A[s*n+j]=z;}
return A.slice(((1<<n)-1)*n).reduce((s,x)=>s+x,0);}

const assert=(p,s)=>{if(!p)throw Error(s);};
const eq=(a,b,s)=>assert(JSON.stringify(a)===JSON.stringify(b),s+": "+JSON.stringify(a));
const sums=(n,D)=>{
 const dp=Array.from({length:1<<n},()=>Array(n).fill(0)), P=Array.from({length:1<<n},()=>Array(n+1).fill(0));P[0][0]=1;
 for(let v=0;v<n;v++)dp[1<<v][v]=1;
 for(let s=1;s<1<<n;s++)for(let i=0;i<n;i++)if(s>>i&1)for(let j=0;j<n;j++)if(!(s>>j&1)&&D.includes((j-i+n)%n))dp[s|1<<j][j]+=dp[s][i];
 const h=dp.map(v=>v.reduce((a,b)=>a+b,0));
 for(let s=1;s<1<<n;s++)for(let a=s;a;a=(a-1)&s)for(let k=1;k<=n;k++)P[s][k]+=h[a]*P[s^a][k-1];
 return P.at(-1).slice(1);
};
function bits(E,rev){return E.reduce((s,e,j)=>s+(rev.some(f=>f[0]===e[0]&&f[1]===e[1])?2**j:0),0);}
const ws={"593":{"n":8,"rev":[[0,1],[0,3],[0,6],[0,7],[1,4],[1,6],[1,7],[2,4],[2,5],[3,6],[6,7]]},"827":{"n":9,"t":944695975,"rev":[[0,1],[0,2],[0,3],[0,6],[0,8],[1,3],[1,5],[1,7],[1,8],[2,3],[2,5],[2,6],[2,7],[3,5],[4,6],[4,7],[4,8],[5,8],[6,7],[6,8]]},"8069":{"n":10,"t":855429882,"rev":[[0,2],[0,4],[0,5],[0,6],[0,7],[0,8],[1,2],[1,5],[1,7],[1,8],[2,4],[2,5],[2,6],[2,7],[2,8],[2,9],[3,5],[3,8],[3,9],[4,8],[5,6],[5,7],[5,8],[5,9],[6,7],[6,9],[8,9]]}};
for(const [p,w] of Object.entries(ws)){
 eq(H(w.n,edges(w.n),bits(edges(w.n),w.rev)),+p,"lower");
 for(let j=2;j*j<=+p;j++)assert(+p%j!==0,"prime");}
const d=(i,j,D)=>D.includes((j-i+7)%7);
const q=(i)=>(i<7?0:i-6);
function blown(n,D,rev){
 const E=edges(n);
 return H(n,E,bits(E,E.filter(([i,j])=>q(i)===q(j)?!d(i,j,D):rev.some(([a,b])=>a===q(i)&&b===q(j)))));
}
eq(blown(10,[1,2,3],[[0,1],[1,3]]),4151,"upper carousel");
eq(blown(10,[1,2,4],[[0,1],[1,3]]),4221,"upper Paley");
eq(blown(10,[1,2,3],[[0,3]]),5789,"second prime quotient");
eq(blown(11,[1,2,3],[[0,3],[0,4]]),56483,"third prime quotient");
const all=[];
for(let m=0;m<8;m++)all.push(sums(7,[1,2,3].map((d,j)=>(m>>j&1)?7-d:d)).map(x=>x/7));
eq(all.map(a=>a[0]).sort((a,b)=>a-b),[25,25,25,25,25,25,27,27],"core");
for(let p of all)eq(p.slice(1),[234,954,2160,2880,2160,720],"profile");
const G=(()=>{
const perms = a=>a.length?a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(y=>[x,...y])):[[]];
const A=perms([0,1,2,3,4]).filter(a=>a.reduce((s,x,i)=>s+a.slice(i+1).filter(y=>y<x).length,0)%2===0);
const k = a=>a.join(""), mul=(a,b)=>b.map(i=>a[i]), inv=a=>a.map((_,i)=>a.indexOf(i)), comm=(a,b)=>mul(mul(mul(a,b),inv(a)),inv(b));
const root=[1,2,3,4,0], same = new Set(A.map(a=>k(mul(mul(a,root),inv(a))))), I=k(A[0]);
const cl=a=>{let s=new Set(), l=[];for(let i=0;i<5;i++)if(!s.has(i)){let n=0,j=i;do{s.add(j);n++;j=a[j];}while(j!==i);l.push(n)}return l.includes(5)?same.has(k(a))?"5A":"5B":l.includes(3)?"3":l.includes(2)?"2":"1"};
const reps=new Map(A.map(a=>[cl(a),a]));reps.set("5A",root);
let out={};for(let [c,r] of reps){let table={},ex={};for(let a of A)for(let b of A)if(k(comm(a,b))===k(r)){let t=cl(a)+":"+cl(b);table[t]=(table[t]??0)+1;ex[t]??=[k(a),k(b)];}out[c]={r:k(r),total:Object.values(table).reduce((s,x)=>s+x,0),table,ex}}
return out;})();
eq(Object.values(G).map(x=>x.total),[300,32,63,65,65],"total commutator fibers");
for(let c of ["5A","5B"]){const t=G[c].table;
 eq([t["5A:5A"]??0,t["5A:5B"]??0,t["5B:5A"]??0,t["5B:5B"]??0],c==="5A"?[10,0,0,0]:[0,0,0,10],"golden-class fiber");}

console.log("Verified literal prime pairs, run profiles, and same-class golden commutators.");
```
