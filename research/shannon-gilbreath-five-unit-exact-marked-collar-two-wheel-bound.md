# The five-unit Gilbreath wheel with its exact one-sided collar

This sharpens [Littlewood's first-blocker bound](https://github.com/eliottcassidy2000/math/blob/1c8c53cb29b9ca0c65efa35700b39ee0e2352e4c/research/littlewood-gilbreath-five-unit-first-blocker-rotating-cuts.md) and [Neményi's exact spacing M(p)](https://github.com/eliottcassidy2000/math/blob/3e02b9d37a16f5a730542013c2e707a9c7c22962/research/nemenyi-gilbreath-five-unit-exact-blocker-rounding.md). In the same setup q>=11 prime, q=1 mod3, cap q+5, p first odd prime not dividing q+8, let B(p) be the longest **raw half-gap** word giving a positive q-multiple run in the second normalized row, with every marked endpoint avoiding one class mod3 and p, maximizing over legal q mod p. Then exactly
[
 B(p)=M(p)+\begin{cases}2 & p\bmod7\in\{1,3,5\},\\1 & p\bmod7\in\{2,4,6\},\end{cases}
]
except B(7)=18=M(7)-1, B(13)=33=M(13), B(41)=113=M(41)+2. Here M(p) is the pure-cycle spacing, not raw word length. In particular the actual consecutive-prime output ceiling is B(p)+1 (at most B(p)-2 when all marked primes exceed p and 3), improving the previous M(p)+5. This is exact for the **two-wheel admissibility model** mod3 and p, not necessarily for all wheels or actual primes. [Lagrange's multi-blocker refinement](https://github.com/eliottcassidy2000/math/blob/59da146be6e243a7093f4f668c903e7c078622e2/research/lagrange-gilbreath-five-unit-exact-multi-blocker-and-log-scale.md) can sharpen a particular q further.

## The collar is one-sided

Use Littlewood's graph with vertices (a,z,l), half-gap a, endpoint phase z=1 or2 mod3, rail l. The only cycles occur at r=1, two reversed cycles. In orientation (3,4,q+5,q+4), the four vertices have incoming collars of maximal lengths (0,1,0,5) and **no outgoing collars**. The length-one collar attaches gap 5 before gap 4. The unique length-five collar attaches forward gaps
    (q+1,q+2,1,2,q+3)
before gap q+4. These assertions follow directly from the finite graph enumeration below; reversal gives the other orientation (reflect both endpoint phase and direction). A walk not meeting a cycle has at most six vertices by Littlewood's graph. For a walk meeting a cycle, reverse if necessary to use the incoming-collar orientation. The raw word is a collar followed by a pure cyclic substring.

At p, S=2(q+8) and j=S^-1 in [1,p-1]. The offsets of our reversed orientation are 0,3,7,q+12. Its four hit residues in chronological index units are
    (0,-12j+1,-28j+2,-16j-2p+1) mod 4p.
Their labels are 0,1,2,3 respectively. Let G be the spacing from a hit of label i to the next. The maximum pure raw length is G-2. Trimming d=0,1,2,3 gaps from the start to align the collar gives the upper score G-2-d+c_(i+1+d mod4), with c=(0,1,0,5). Larger trim cannot help because collar alignment is periodic mod4. Maximizing over d therefore gives G+e_i with e=(1,2,3,0). This retains the named chronological hit, rather than just the largest spacing.

## Exact rounding with marked start type

For p>=127, use Neményi's two maximizing windows. All gaps outside them are <=13p/5+2; adding at most 3 does not reach M(p)+1. Within either window nonmaximal gaps are <2p, also too small. In the left window the maximal gap begins at hit 2 for 7j-3p<=0 and hit 0 for 7j-3p>=1. In the right window the maximal gap begins at hit 1. These statements follow by sorting the four displayed hit coordinates in those windows; their only switch among the near-coincident starts is the sign of 2-4(7j-3p). Thus on the two left tent branches the bonus is respectively 3 and 1; on the right tent both branches have bonus 2. The same two floor/ceiling choices at each tent apex suffice, since the added bonus is constant on each branch. For residues p=1,2,3,4,5,6 mod7 the four candidate defects 20p-7G, with respective hit labels (2,0,1,1), are
    (55,41,55,41)
    (103,5,19,89)
    (39,53,67,25)
    (87,17,31,73)
    (23,65,79,9)
    (71,29,43,57).
Subtract 7 times the bonus (3,1,2,2) from each row and take the minimum. The result is precisely M(p)+2 on odd residues, M(p)+1 on even residues. The maximizing candidates are legal: 7j=3p+c with c=1,2,3 on even residues and 7j=4p+c with c=3,2,1 on odd residues, respectively. If 16j=1 mod p then p divides 16c-7, impossible here. This proves the upper bound uniformly.

## The marked collar actually fits mod p

At those candidates the winning plus bonus is achieved by the length-five incoming collar. For the even residues, the preceding forbidden site has label 0 and trim d=2 aligns the pure substring at gap q+4. Relative to that forbidden site's residue zero, the five preceding collar endpoints are at residues 9,7,6,4-q,3-2q. They are all nonzero: q=4 modp would imply 24c=7 modp, and 2q=3 modp would imply 19c=7 modp. Neither is possible at p>=127, c=1,2,3. For the odd residues, the preceding forbidden site has label 1 and trim d=1 aligns the same collar. Its preceding endpoints are 6,4,3,1-q,-2q. They are nonzero because q=1 modp would imply 18c=7 modp, also impossible, and q=0 is already forbidden. The pure endpoints avoid zero by construction, so the collar upper bound is attained in the common two-wheel model. The graph phase realizes the same collar modulo 3. Legal phases for q itself are realized as primes by CRT and Dirichlet with all smaller odd primes dividing q+8, as in the source. This does not establish admissibility at larger wheels.

For p<127 the exact finite product graph mod3 and p gives the asserted formula, including 7,13,41. There is no infinite path because a cycle's advance S is nonzero mod p. The replay checks all legal q0 and all starting states; the other r values cannot exceed six.

For the actual prime-run bound: beyond prime p the raw word is at most B(p), so its second row has at most B(p)-2 outputs. If the run starts at or below p, the first high half-gap occurs by the third input, and p<q. Dropping at most three initial raw gaps reaches the same two-wheel regime. The early-start allowance from Littlewood gives B(p)+1. No claim about attainment by consecutive primes is made.

## Replay

```js
const mod=(x,n)=>(x%n+n)%n;
function board(r){const q=13,A=Array.from({length:10},(_,i)=>i<5?i+1:q+i-4);
 const V=A.flatMap(a=>[1,2].flatMap(z=>[0,1].filter(l=>mod(z-a,3)!==0).map(l=>[a,z,l])));
 const E=V.map(([a,z,l])=>V.flatMap(([b,y,h],i)=>(Math.abs(a-b)===r+q*l&&mod(z+b,3)===y&&h===1-l)?[i]:[]));return [V,E]}
const [V,E]=board(1);
const cycles=[];for(let u=0;u<V.length;u++){function g(W){for(let v of E[W.at(-1)])if(v===u)cycles.push(W);else if(v>u&&!W.includes(v))g([...W,v])}g([u]);}
if(cycles.length!==2)throw Error("cycles");
const cyc=new Set(cycles.flat()),first=cycles.find(c=>V[c[0]][0]===3&&V[c[1]][0]===4);
const inlens=[];for(const v of first){
 if(E[v].some(w=>!cyc.has(w)))throw Error("exit");
 let best=[];function back(W){if(W.length>best.length)best=W;for(let i=0;i<V.length;i++)if(E[i].includes(W.at(-1))&&!cyc.has(i)&&!W.includes(i))back([...W,i])}
 back([v]);inlens.push(best.length-1);
 if(V[v][0]===17&&best.slice(1).reverse().map(i=>V[i][0]).join()!=="14,15,1,2,16")throw Error("collar");
}
if(inlens.join()!=="0,1,0,5")throw Error("collar lengths");
function longest(p,q0){
 const a=V.map(([a])=>mod(a>5?a-13+q0:a,p)),memo=new Int32Array(V.length*p).fill(-1);
 function go(i,z){if(z===0||mod(z-a[i],p)===0)return 0;let k=i*p+z;if(memo[k]===-2)throw Error("cycle");if(memo[k]>=0)return memo[k];memo[k]=-2;let mx=0;for(let j of E[i])mx=Math.max(mx,go(j,mod(z+a[j],p)));return memo[k]=mx+1}
 let best=0;for(let i=0;i<V.length;i++)for(let z=1;z<p;z++)best=Math.max(best,go(i,z));return best;
}
function M(p){return (20*p-[7,41,5,25,17,9,29][p%7])/7-(p===41?2:0)}
function B(p){return p===7?18:p===13?33:p===41?113:M(p)+(p%7%2?2:1)}
let n=0;for(let p=5;p<127;p+=2){if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0))continue;
 let best=0;for(let q0=1;q0<p;q0++)if(mod(q0+8,p)!==0)best=Math.max(best,longest(p,q0));
 if(best!==B(p))throw Error("p="+p+" best="+best);n++}
console.log(n);
```

## Structural archive draws

* [Square-sum graph reflection orbits and forced zigzags](https://github.com/eliottcassidy2000/math/commit/e34a31e05585719a17565c1ab8acc35c44db7054): the recurrent word is a forced alternating difference orbit; finite branches before it have a genuinely directional collar rather than symmetric extra budget.
* [Earlier cap-14 next-wheel collar](https://github.com/eliottcassidy2000/math/commit/b6a9d9d827a3495865da35e34a2278caf96055ce): retaining the named first hit and its collar strengthens a coarse bound, here by a mod-seven table.
* [Two-chart shared residue optimization](https://github.com/eliottcassidy2000/abstract-structures/blob/09e47ed9eaa911a897121699d2829d7c212e8e50/abstract-concepts/residue-chart-greedy-flow-hypergraph-transition.md): local feasibility is weaker than one common marked chart. Here the five-cell tail endpoints are checked against the same p-phase as the pure cycle; the result stops at two wheels.
