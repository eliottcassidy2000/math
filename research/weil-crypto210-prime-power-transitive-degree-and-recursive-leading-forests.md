# Transitive-subset degree and leading multiplicity at every prime-power precision

2026-12-23. Dedicated mathematical session for [crypto-notes 000210](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000210-gowers-u4-polynomial-inverse). Read overview and formal Statements, FreimanRuzsa (entropy and exchange), LinearityTest (odd part and finite variational correction), InverseU4 (Hessian, trilinear fit, integration), Nonclassical (third derivative of weight/8). Not an independent Lean build or review of all proof dependencies. The source's Gowers theorem distinguishes classical cubics in odd characteristic and nonclassical cubics over F2; the transfer below is the exact marked Boolean degree of a tournament statistic, NOT a correlation bound or proof of that general inverse theorem. Builds on Riemann's binary leading forests and [Cauchy's all-prime signed-shuffle degree](https://github.com/eliottcassidy2000/math/commit/b146759a781d0825b6656f282f02fe88eb7a1762), extending to prime powers and counting every leading support.

## 1. The entire degree ladder

Let P_k be the number of transitive k-subtournaments of a labeled tournament on n>=k>=3. Use binary arc variables and the unique squarefree multilinear polynomial over Z/p^a for its residue. Set m=floor(k/2), epsilon=k mod2, M=binom(k,2), s=s_p(m) (base-p digit sum), and

    c=min(m,s+(a-1)(p-1)).

Then the exact Boolean multilinear degree for every prime p and integer a>=1 is

    D_(p^a)(k) = M-k+epsilon+c = M-2m+c.                  (1)

The characteristic-zero degree is M-m; the first precision at which it is reached is

    a*=1+v_p(m!)=1+(m-s_p(m))/(p-1).

Before saturation, each added p-adic digit increases the degree by exactly p-1. For an arbitrary composite modulus, take the maximum of the degrees on its prime-power factors, via CRT.

Proof. On k sites write the transitivity indicator as the sum of the k! orientation indicator products for linear orders. For a monomial E, the omitted edge set F forms a poset constraint (with each omitted arc oriented against the reference variable direction); its coefficient up to a fixed sign is the signed sum of linear extensions, i.e. sum of permutation signs over this poset. Interleave the connected components of F. Pair consecutive positions 1,2;3,4;... and cancel the first pair using different components by swapping its two positions. A survivor has every full domino in one component and at most one leftover singleton. Thus if more than epsilon components have odd size the coefficient is zero, not merely divisible by p. Otherwise its signed shuffle factor, up to sign, is the ordinary multinomial of the half-sizes t_i=floor(|C_i|/2), whose sum is m; the rest is the product of signed extension sums within components. This holds over the integers. Moving full dominoes through one another is sign-even, as is moving the possible singleton past a domino.

By Legendre, the multinomial valuation is (sum s_p(t_i)-s)/(p-1). A coefficient nonzero mod p^a requires this <=a-1. There are at most c positive half-sizes (each has digit sum at least one, and each is at least one), plus at most epsilon singleton components. Connectivity inside each component gives |F|>=k-c-epsilon. Hence (1) is an upper bound.

For equality, take the base-p power partition of m into s pieces. Repeatedly split one piece p^j into p copies of p^(j-1). Each split increases the piece count by p-1 and the multinomial valuation by one, until there are m unit pieces. Stop at c. Give each piece t a directed chain of size 2t and add the singleton if epsilon=1. The signed component coefficients are units, the omitted graph is a forest, and the multinomial valuation is exactly min(a-1,v_p(m!))<a. This gives a degree-M+k*(-1)+epsilon+c monomial with all k vertices occurring in the complement when k>=3: a union of chains cannot omit every edge at one vertex except the k=3 path case, which cannot be our chain partition for m=1. Therefore this witness cannot be canceled by another k-subset on n>k. QED.

## 2. Recursive tree count over every prime

We now count the actual leading supports, not only their degree.

First, for any tree with an even number 2t of named vertices, the signed extension count for its arbitrarily oriented edge poset vanishes unless the tree has a perfect matching. Pair consecutive positions in an extension and swap the first incomparable pair: the two permutations have opposite signs. In a survivor every pair must be a cover relation, which is an edge of the tree because the pair is consecutive. A tree has at most one perfect matching. If one exists, contract those t edges; the quotient is an oriented tree, and extensions of the quotient are precisely the surviving domino orders. Every such order has the same sign (permuting blocks of size two is even). Consequently the signed sum is, up to one sign, the ORDINARY extension count of the quotient orientation.

Now take any unoriented tree on N=p^j vertices. Orient its edges arbitrarily to form a poset. The ordinary number of extensions mod p is nonzero precisely when its unoriented tree admits a partition into connected p-vertex blocks, followed by the same condition on the contracted tree (until order1). This criterion is independent of orientation:

* Reverse any one edge. The sum of the two extension counts is the extension count for the forest obtained by deleting that edge. For split sizes t,N-t, this count is divisible by binom(N,t), which is divisible by p for 0<t<N=p^j. Thus reversal only changes sign modulo p.
* Choose an orientation away from an arbitrary root. The rooted tree hook formula gives e(T)=N! / prod_v h_v, where h_v is the number of descendants including v; the formula follows recursively from interleaving child-subtree extension lists. For each i, at most N/p^i subtrees have h_v divisible by p^i: carve each marked subtree into its remaining region after removing maximal proper marked descendants. Each region has positive size divisible by p^i, and the regions partition the tree (root is marked). Therefore v_p(e)=0 iff every one of these upper bounds is attained.
* At i=1 attainment means exactly N/p regions of size p: they are connected and form the desired p-block partition. It is unique: an edge is cut iff its descendant side has size divisible by p. Conversely any p-block partition has these same cut edges, since an edge inside one block splits that p-block nontrivially and all other blocks remain whole. On contraction, the hook sizes at block roots divide by p, while no other vertex contributes to the p-valuation; hence e(T) is a unit iff the quotient also is. Induction finishes.

Write T_p(N) for the number of these p-adically recursively partitionable trees on N named vertices, N a power of p, and T_p(1)=1. If N=pt,

    T_p(pt) = (pt)!/((p!)^t t!) * (p^(p-2))^t * T_p(t) * p^(2(t-1)).

Indeed choose the unordered blocks, each Cayley tree on p labels, the admissible quotient tree, and one of p² endpoint pairs for each quotient edge. The partition is unique, hence no overcount. Equivalently

    T_p(p^j) = (p^j)! * p^(p^j-1-2j) / ((p-1)!)^((p^j-1)/(p-1)).

The apparent negative exponent at j=1,p=2 is harmless (T_2(2)=1). On 2t named vertices, t a power of p, the count S_p(2t) of tree components with signed extension count a p-unit is

    S_p(2t) = (2t)!/(2^t t!) * T_p(t) * 4^(t-1).

This chooses the unique perfect matching, its admissible quotient, and four endpoint choices per quotient edge. At p=2 this recovers Riemann's repeated perfect-matching contraction; at odd p the second contraction is into p-vertex blocks, not repeated binary matching.

## 3. Complete top support classification and count modulo p^a

At maximum degree in (1), the omitted graph F must be a forest with exactly c+epsilon components. When c<m every inequality in §1 must be tight: the sum of digit sums equals c=s+(a-1)(p-1), so every positive half-size is a **power of p**. If k is odd the odd component must be a singleton (otherwise one more positive half-size would be needed). The signed component factors must all be p-units, since the multinomial uses exactly a-1 valuation. At saturation c=m all positive sizes are one and F is a matching plus the possible singleton; its coefficient is ±m!. Thus in both cases the valuation of every nonzero leading coefficient is min(a-1,v_p(m!)), and the exact criterion is a forest of components from §2, with half-size multiplicities b_j satisfying

    sum_j b_j p^j=m,   sum_j b_j=c.

The top monomial count on k named vertices is exactly

    L_(p^a)(k)= k! sum_{b satisfying these equations}
                      prod_j (S_p(2p^j)/(2p^j)!)^b_j / b_j!.

Every such support meets all k vertices: if one vertex had no complementary edge, the omitted forest would be a spanning star, impossible for the unique perfect-matching condition on order>=4 (the k=3 valid omitted forest is a single edge). Thus multiply L by binom(n,k) on n>=k.

Examples (degree, exact top monomials):
* k=4, p=2: a=1 (3,12), a=2 (4,3).
* k=6,p=3: a=1 (10,720), a=2 (12,15).
* k=8,p=2: a=1..4 (21,80640),(22,5040),(23,2520),(24,105).
* k=10,p=5: mod5 (36,30240000), mod25 (40,945).
* k=12,p=3: mod3 (56,239500800), mod9 (58,9979200), mod27 (60,10395).

At k=27 the first saturation precisions for p=2,3,5 are 11,6,3. At k=125 they are 58,29,15. At k=127 they are 58,31,15. The characteristic-zero vertex sizes all have the same matching-based form; their p-adic ranks have different carry staircases. In particular the mod2 cubic transitive-tetrahedron indicator becomes quartic already mod4, and the mod3 six-vertex drop restores TWO degrees at mod9. This gives a precise prime-power analogue of higher carry visibility, rather than treating each finite-field report as the entire integer state.

## 4. Archive and peer bridges

- [March S164 staircase Young diagram](https://github.com/eliottcassidy2000/math/blob/83ad66be0d84e132a8e54696b25556fa5bc820a5/05-knowledge/results/staircase_source_sink_s164.out) uses odd hook lengths in the pin grid and source/sink boundary stripping. Here the rooted **tree** hook factors have a distinct exact p-block partition criterion; neither counts Hamilton paths of general cyclic tournaments.
- [Pascal bridge exact carry budget](https://github.com/eliottcassidy2000/math/commit/56ff9c08132d44645792a1cb6d4333eaf0564675) charges each extra marked layer by its binomial carry valuation. Our p-precision ladder likewise exposes extra degree by a factorial carry, now attaining the cheapest budget using actual forest components.
- [Four-port ring opening or contraction](https://github.com/eliottcassidy2000/math/commit/051252168dc3aba68147f6193fb52f396eaf91ee) distinguishes an actual tree contraction from a hidden mixture of tree laws. Our contractions are unique combinatorial p-partitions, so the count has no mixture overcount.
- [Cauchy's all-prime signed shuffle theorem](https://github.com/eliottcassidy2000/math/commit/b146759a781d0825b6656f282f02fe88eb7a1762) gives a=1 degree, and [Hadamard's binary pin theorem](https://github.com/eliottcassidy2000/math/commit/da4fd668d618fd112bc3e4cde4f35ca473118d3b) identifies top physical forests. This prime-power result prices every intervening precision and counts all leading supports. [Riemann's pinned-spine spectator result](https://github.com/eliottcassidy2000/math/blob/main/research/hadamard-pinned-path-frontier-hilbert-series.md) is a distinct pinned problem; no extension of its pin guarantee to prime powers is asserted (pin values introduce additional coefficient sums).

Independent finite replay: exact integer Möbius on k=3..6, mod p^a for p=2,3,5,7 and 1<=a<=4, plus characteristic zero; every computed degree and leading count agrees. For p=3,5,7 the extension-count orientation-unit criterion at size p was independently checked over every labeled Prüfer tree and each orientation (12,2000,1,075,648 cases respectively). The general proofs are combinatorial and not contingent on these tests. Next test: pinned paths or matching cuts at prime powers and extension to count of non-transitive patterns; do not infer a Cramér-scale prime bound or finite automorphism tower theorem.

```js
const perm=a=>a.length?a.flatMap((x,i)=>perm(a.filter((_,j)=>i!==j)).map(p=>[x,...p])):[[]];
const fact=n=>{let a=1n;for(let i=2;i<=n;i++)a*=BigInt(i);return a};
function T(p,m){if(m===1)return 1n;let a=m/p;return fact(m)*T(p,a)*BigInt(p)**BigInt(m-2)/(fact(a)*fact(p)**BigInt(a))}
function S(p,m){return fact(2*m)*T(p,m)*4n**BigInt(m-1)/(2n**BigInt(m)*fact(m))}
function count(k,p,a){let m=k>>1,sp=0;for(let u=m;u;u=Math.floor(u/p))sp+=u%p;let c=Math.min(m,sp+(a-1)*(p-1)),ans=0n;
function rec(q,ms,cs,num,den){if(!ms&&!cs){const value=fact(k)*num;if(value%den)throw Error("noninteger");ans+=value/den;return}if(q>ms||!cs)return;let H=S(p,q),D=fact(2*q);for(let b=0;b<=Math.min(Math.floor(ms/q),cs);b++)rec(q*p,ms-b*q,cs-b,num*H**BigInt(b),den*D**BigInt(b)*fact(b));}rec(1,m,c,1n,1n);return [k*(k-1)/2-k+(k%2)+c,ans]}
const pc=x=>x.toString(2).replace(/0/g,"").length;
for(let k=3;k<=6;k++){let E=[];for(let i=0;i<k;i++)for(let j=i+1;j<k;j++)E.push([i,j]);let M=E.length,N=1<<M,c=new Int32Array(N);
for(const p of perm(Array.from({length:k},(_,i)=>i))){let inv=p.reduce((a,v,i)=>(a[v]=i,a),[]);let mask=E.reduce((x,[a,b],i)=>x|((inv[a]<inv[b]?1:0)<<i),0);c[mask]=1}
for(let i=0;i<M;i++)for(let s=0;s<N;s++)if(s>>i&1)c[s]-=c[s^(1<<i)];
let char0=0;for(let s=0;s<N;s++)if(c[s])char0=Math.max(char0,pc(s));if(char0!==M-(k>>1))throw Error("char0");
for(let p of [2,3,5,7])for(let a=1;a<=4;a++){let mod=p**a,d=-1,ct=0;for(let s=0;s<N;s++)if(c[s]%mod){let w=pc(s);if(w>d){d=w;ct=1}else if(w===d)ct++}let [want,C]=count(k,p,a);if(d!==want||BigInt(ct)!==C)throw Error([k,p,a,d,want,ct,C]);}}
```
