# A000568 by reading Gallai trees: chains, cyclic nodes and new prime quotients

Let a_n be the number of unlabeled tournaments on n vertices and A(x)=Σ_{n≥1} a_n x^n (the empty tournament, if included, is the constant 1). The right local object to record is not just a prime tournament Q, but its **vertex cycle index**
Z_Q(p₁,p₂,…)=|Aut Q|⁻¹ Σ_{g∈Aut Q} ∏_j p_j^{c_j(g)}.
Prime here means no module of size between 2 and |Q|−1; take |Q|≥3. A module is a vertex subset all of whose members are seen identically by each outside vertex.

By [Gallai's modular decomposition](https://cdm.ucalgary.ca/article/download/67935/54027#page=6), every tournament has one canonical strong-module tree. A nontrivial root is either a linearly ordered chain of at least two strong components, or a prime quotient with one tournament attached at each quotient vertex. The difference is not cosmetic: the chain has ordered children, and at a prime node the children are read modulo precisely the root's automorphisms. If S counts strongly connected tournaments including the singleton, the component order gives A=S/(1−S). Thus

    A/(1+A) = x + Σ_[Q prime] Z_Q(A(x), A(x²), A(x³), …).

For a quotient permutation, a cycle of length j forces its j attached children to be isomorphic, giving A(x^j). This proves the equation by Burnside. This is a positive grammar before the chain elimination, and every coefficient follows from smaller child sizes plus genuinely new prime-quotient data. All quotient automorphism groups have odd order: an involution would swap two vertices, reversing the arc between them. Hence the only substitutions are x, x³, x⁵, x⁷, … . This separates the even and odd sizes without pretending that the two coefficient lists decouple.

## Small-rung check

Each row separates the contributions by the root actually used, so it checks the tree rule and not merely the total.
  
| Size | Chain root | C₃ root | Prime root size 5 | Prime root size 6 | New prime root | Total |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 1 | — | — | — | 1 | 2 |
| 4 | 3 | 1 | — | — | 0 | 4 |
| 5 | 6 | 3 | — | — | 3 | 12 |
| 6 | 21 | 9 | 11 | — | 15 | 56 |
| 7 | 103 | 26 | 44 | 86 | 197 | 456 |

The cycle index of C₃ is (p₁³+2p₃)/3. At five the three prime quotients are two rigid ones and one with C₅ rotation, so the weight is 2p₁⁵+(p₁⁵+4p₅)/5. At six there are fourteen rigid ones and one whose automorphism group C₃ acts in two three-cycles, giving 14p₁⁶+(p₁⁶+2p₃²)/3. Thus adding one vertex to the six-vertex roots gives 14·6+2=86, visibly counting vertex orbits rather than Hamilton paths or labeled extensions. At five, adding two vertices to a rigid quotient offers two child types at a single site or the unique doubleton at two sites; rotation gives 4 total orbits for the rotatable quotient. These give 2(2·5+10)+4=44.

The prime data were checked by exact labeled orbit marking (up to size 7), testing every proper nonsingleton subset for the module property:
```js
function census(n){const e=[],idx=Array.from({length:n},()=>[]);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){idx[i][j]=idx[j][i]=e.length;e.push([i,j]);}const perms=[];function rec(p,m){if(p.length===n){let map=e.map(([i,j])=>idx[p[i]][p[j]]),flip=e.reduce((z,[i,j],k)=>z|(+(p[i]>p[j])<<map[k]),0); const seen=Array(n).fill(false),type=[];for(let i=0;i<n;i++)if(!seen[i]){let a=i,l=0;do{seen[a]=true;l++;a=p[a]}while(a!==i);type.push(l)}perms.push([map,flip,type.sort((a,b)=>a-b).join(".")]);return;}for(let i=0;i<n;i++)if(!(m>>i&1))rec([...p,i],m|1<<i)}rec([],0);
const seen=new Uint8Array(1<<e.length),types={};let all=0,prime=0;const arrow=(m,i,j)=>((m>>idx[i][j]&1)^(i>j?1:0));
for(let m=0;m<seen.length;m++) if(!seen[m]){all++;let isprime=true; for(let b=1;b<(1<<n)-1&&isprime;b++){if(!(b&(b-1)))continue;let a=31-Math.clz32(b),ok=true;for(let j=0;j<n&&ok;j++)if(!(b>>j&1))for(let i=0;i<n&&ok;i++)if(b>>i&1&&arrow(m,a,j)!==arrow(m,i,j))ok=false;if(ok)isprime=false;}let fix={};for(const [map,flip,ty] of perms){let x=flip;for(let j=0;j<e.length;j++)if(m>>j&1)x^=1<<map[j];seen[x]=1;if(x===m)fix[ty]=(fix[ty]??0)+1;}if(isprime){prime++;let s=JSON.stringify(Object.fromEntries(Object.entries(fix).sort()));types[s]=(types[s]??0)+1;}}
return {n,all,prime,types};}
for(const n of [3,4,5,6,7]) console.log(census(n));
```

## What level 11 and Dynkin diagrams actually suggest

For the [level-11 weight-two newform](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/11/2/a/a/), there are two different local-to-global rules: the eta product has additive size grading, while Hecke multiplicativity assembles coefficients across coprime indices and prime-power recurrences. The tournament identity above is closer to a third operation, **substitution**, with Adams maps A(x)↦A(x^j) controlled by actual vertex cycles. The shared idea is to retain the local symmetry before taking a scalar count; it is not an identification of tournament roots with arithmetic primes. For example, tournament counts are already not multiplicative: a₆=56, whereas a₂a₃=2. The useful Dynkin analogue is an assembly diagram with node types and local quotient symmetries; the graph of the tree alone forgets which prime quotient occurred. Even the number of prime quotients is insufficient: on five vertices, a rigid prime and the cyclic prime both contribute one at five, but contribute 5 and 1 respectively to single insertion at six.

There is also a rigorous limit on any proposal to replace the entire rule by a fixed finite linear Dynkin transfer. Since every isomorphism class has at most n! labelings, a_n≥2^{n(n−1)/2}/n!. A fixed finite linear transfer with constant weights grows at most exponentially and therefore cannot generate all a_n. More generally a polynomial-coefficient linear recurrence would give a_n≤exp(O(n log n)) by solving for its last term past the finitely many roots and bounding each rational coefficient by a fixed polynomial. Hence the ordinary generating series is not D-finite. This does not rule out a nonlinear recursive description. It tells us where to look: a growing quotient alphabet (or a genuinely nonlinear substitute), not a fixed finite linear diagram. The exact unresolved request is a direct structural catalogue of the prime-root cycle-index weights; the tree formula has removed the need to recensus composite roots.
