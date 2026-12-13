# Three fixed ports, a dyadic fringe, and the Petersen fifteen

The [curvature card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/curvature-and-duality/README.md) keeps degree, girth, root and curvature separate; the [clock card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/README.md) asks what the mark remembers. The old [Platonic/Cayley table](../05-knowledge/results/platonic_primes_s116k.out) uses Q(u)=(1+u)/(1−u), and the [3-to-5 atlas](../05-knowledge/results/three_to_five_duality_berggren_platonic_petersen_faces_20261208.md) already identifies the 15 Petersen edges with five singleton fibers of three pairings each. The earlier [ternary cover](../05-knowledge/results/nested_bucket_ternary_moore_cover_berggren_20261208.md) gives neutral versus connected cyclic sheet transport. The point here is to compute what physical incidence does to that transport, and to locate where a dyadic pole rule can actually come from.

## 1. A marked model produces the five primes, not a consequence of ternary cover alone

Take a cubic non-backtracking tree, fix its three root ports, and distinguish one incoming edge for a separate fringe. With that edge already traversed, each further step has two choices. At depth k the terminal fringe has 2^k addresses. Keep the three root ports as fixed marks in a disjoint register, and use the current fringe (not all previous levels) as the free register. Its width is p_k=3+2^k. For k≥1 it is odd, so one can make a degree-two Moore cycle by closing a cyclic order of these addresses; this closing is extra data, not an adjacency claim in the tree. The corresponding merge of siblings, fixing the three ports, reads (p+3)/2. Equivalently in the archived Cayley coordinate u=(p−1)/(p+1) the merge is u↦1/(3−2u), with fixed coordinates u=1/2 and the pole u=1.

The fixed register is the 3. There is no 5→3 merge: 5 merges to the even width 4, and 3 is the separate fixed core (and the smallest simple odd Moore cycle). The prime prefix of the nonempty odd fringes is 5,7,11,19; the next width is 35=5·7. Thus 19 is the last member **before the first composite**, not the greatest prime of the whole ray (67 is a later prime). This is a derivation given the fixed-ports/single-fringe rule, not a proof that the rule is forced by the ternary Berggren tree. If you use all three forward choices in that tree in the same additive rule, 3+3^k is even; with two ternary fringes, 3+2·3^k is divisible by 3 for k≥1. True connected ternary covers multiply the whole length by 3, so cannot connect consecutive *distinct primes* in this chain. Classical spherical face primes are 3 and 5 only; this is an extended polygon-prime register, not a classification of five face primes.

## 2. Petersen's edges give a natural 3-cover, but physical parity changes the answer

The [Pythagorean quarter-turn](../05-knowledge/results/pentagonal_moore_collatz_tournament_20261209/README.md) reaches the five inner-rail sites 0,±1,±2 from one root in at most two steps. At width five it closes along with the outer rail and realizes the cubic diameter-two Moore graph, Petersen. In its duad chart, an edge is xy|zw, a pairing of the four letters other than its omitted label. Write F_a for the three edges omitting a. Give each F_a its separate triangle of pairing changes. These are not triangles of Petersen or, in general, of its line graph.

**Physical transport theorem.** The line graph L(P) of Petersen canonically covers K5 with fibers F_a. Along a→b, the physical matching is relabeling by the transposition (a b): from xy|zw, if b=x, it keeps zw and pairs a with y. It is the unique edge in the next fiber sharing a duad. A simple base m-cycle has monodromy equal to the action of an (m−1)-cycle on the three pairings of the four nonstarting letters (the product of successive swaps fixes the starting letter). The action S4→S3 has kernel the Klein four group and preserves permutation sign: a transposition in S4 fixes one pairing and exchanges two. Hence:
 
| Base cycle | Physical return on the three sheets | Physical lifted cycles |
| --- | --- | --- |
| triangle | transposition | 3 and 6 |
| quadrilateral | 3-cycle | 12 |
| pentagon | transposition | 5 and 10 |

In fact **every odd closed base walk has a transposition as return**, even with repetitions: the swapping word has odd sign, and on returning it fixes the starting omitted letter. The parity double cover that records the orientation of each pairing triangle is therefore the all-cross (bipartite) double cover of K5. This explains the failure of the physical pentagon lift without claiming that the 15-vertex line graph is non-Hamiltonian. It is Hamiltonian: the replay gives a physical circuit whose projected labels are 4,2,3,1,2,4,0,3,2,0,4,1,3,0,1. That projection is not a five-letter period repeated three times.

## 3. How the 15-cycle and the five triangles coexist

Mark a directed cyclic order of the five labels and use its rotation g to identify the five fibers. Choose a cyclic order of the three pairings of one fiber and transport it by g, giving one permutation r of the 15 sites, with five disjoint triangle orbits. Then r and g commute. The single step h=gr has one 15-cycle and h^5=r^2: the five triangles are exactly its step-five orbits (up to reversing cyclic direction). Both marked rotations admit this description, but h is **not** the physical line-graph transport. One cannot get this step from relabeling only: an element of S5 cannot have order 15.

More generally choose any cyclic shift t_a in Z/3 on each forward matching, in these coordinates. One lap adds their sum; 81 choices give three 5-cycles, 162 give a single 15-cycle. The five vertical triangles are a separate operation throughout. If you retain the physical matching on four seams and exchange two destinations on the fifth, exactly two of the three swaps make the odd return a 3-cycle, and the remaining swap makes it identity. Zero seam changes cannot yield the connected ternary lift. A pure cyclic-shift correction to a physical return is even and cannot repair its odd sign, regardless of the number of seams; the one required repair changes the sign.

There is also an exact tournament dictionary, rather than just three instances of the number 15. In the cyclic tournament on Z/5 with steps +1,+2, send a Hamiltonian word (v0,v1,v2,v3,v4) to the Petersen edge v1v2|v3v4 with omitted mark v0. Starting at 0 the only step words are 1111, 2112, 2222. Their pairings are, respectively, 12|34, 14|23, 13|24. Translation proves bijectivity on all 15 words and commutes with the marked five-rotation. Thus path tilings, ternary cover, and cubic edge pairs use *the same marked states*. They do not share all transitions. In particular one cannot infer cyclic monodromy from those common fibers. Compare the [paired Frobenius warning](../05-knowledge/results/riemann_platonic_pentagon_petersen_frobenius_brauer_trade_20261211.md): single-object counts do not determine joint transport.

## Exact replay

```js
const X=[0,1,2,3,4], M=31, mod=(a,b)=>(a%b+b)%b;
const D=X.flatMap(a=>X.filter(b=>b>a).map(b=>(1<<a)|(1<<b))).sort((a,b)=>a-b);
const E=D.flatMap((a,i)=>D.slice(i+1).filter(b=>!(a&b)).map(b=>[a,b]));
const O=E.map(([a,b])=>Math.log2(M^a^b)), F=X.map(x=>O.flatMap((y,i)=>x===y?[i]:[]));
const adj=(i,j)=>E[i].some(a=>E[j].includes(a)), tr=(i,y)=>F[y].find(j=>adj(i,j));
const act=(i,g)=>{let f=E[i].map(a=>X.reduce((b,k)=>b|((a>>k&1)<<g[k]),0));return E.findIndex(e=>f.every(a=>e.includes(a)));};
const perms=t=>t.length?t.flatMap(x=>perms(t.filter(y=>y!==x)).map(a=>[x,...a])):[[]];
let checks=0;const ok=(b,s)=>{if(!b)throw Error(s);checks++};
function type(p){let S=new Set(),c=[];p.forEach((_,i)=>{let n=0;while(!S.has(i)){S.add(i);i=p[i];n++}if(n)c.push(n)});return c.sort((a,b)=>a-b).join(",");}
for(const x of X)for(const y of X)if(x!==y)for(const i of F[x])
 ok(F[y].filter(j=>adj(i,j)).length===1&&tr(i,y)===act(i,X.map(z=>z===x?y:z===y?x:z)),"local lift");
for(let m=3;m<=5;m++)for(const g of perms(X)){
 const w=g.slice(0,m), p=F[w[0]].map(i=>F[w[0]].indexOf([...w.slice(1),w[0]].reduce(tr,i)));
 ok(type(p)===(m%2?"1,2":"3"),"physical loop");
}
const g=X.map(x=>mod(x+1,5)), a=[1,2,0,3,4], R=X.map(x=>F[0].map(i=>act(i,X.map(j=>mod(j+x,5)))));
const w=[0,2,1,10,9], all=[...w,...w.map(i=>act(i,a)),...w.map(i=>act(act(i,a),a))];
ok(new Set(all).size===15&&all.every((i,j)=>adj(i,all[(j+1)%15])),"physical Hamilton not a pentagon cover");
let connected=0, repair=0;
for(let s=0;s<243;s++){
 let t=X.map(j=>Math.floor(s/3**j)%3), good=t.reduce((a,b)=>a+b,0)%3!==0;
 let p=O.map((x,i)=>R[mod(x+1,5)][mod(R[x].indexOf(i)+t[x],3)]);
 ok(type(p)===(good?"15":"5,5,5"),"ternary voltages");connected+=+good;
}
for(const cut of X)for(const [u,v] of [[0,1],[0,2],[1,2]]){
 const p=O.map((x,i)=>{let j=F[x].indexOf(i);return tr(x===cut?F[x][j===u?v:j===v?u:j]:i,mod(x+1,5));});
 ok(type(p)==="15"||type(p)==="5,5,5","parity-changing repair");repair+=+(type(p)==="15");
}
ok(repair===10,"two good swaps per seam");
const H=new Set(), pair=(a,b)=>(1<<a)|(1<<b);
for(const p of perms(X))if(p.slice(1).every((x,j)=>[1,2].includes(mod(x-p[j],5)))){
 const e=[pair(p[1],p[2]),pair(p[3],p[4])], i=E.findIndex(f=>e.every(a=>f.includes(a)));
 ok(i>=0&&O[i]===p[0]&&!H.has(i),"path bijection");H.add(i);
}
ok(H.size===15,"all path tilings");
console.log({checks,connected,neutral:243-connected,repair,paths:H.size,physicalCircuit:all,projected:all.map(i=>O[i])});
```
