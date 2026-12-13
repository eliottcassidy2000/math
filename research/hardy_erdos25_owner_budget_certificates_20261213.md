# Exact certificates for one-sided overlap budgets in Erdős #25

[Gauss's one-sided marked-face theorem](https://github.com/eliottcassidy2000/math/commit/d543a740d6ebda8dda860c3f10898354cb7fdfb8) admits fractional ownership of compatible gcds. The finite problem now has two explicit certificates: a weighted overlap dual for the best fractional budget, and a 2-SAT test for an integer budget of one. They are not interchangeable: an actual CRT realization has fractional budget one and integer budget two. This is a diagnostic for the restricted density theorem, not a density result for every progression family.

## The sharp fractional budget is a weighted overlap ratio

For a finite family, put one edge e=ij in G for each distinct compatible pair, labelled by its physical gcd g_e. Self faces are handled separately in Gauss's theorem, not counted as edges here. Let B_* be the minimum over nonnegative weights θ_(i,g) with θ_(i,g_e)+θ_(j,g_e)≥1 for every edge e, of the largest row sum of θ. For nonnegative edge weights λ, define the heaviest same-gcd load at row i by
```
M_i(λ) = max_g sum_{e incident to i, g_e=g} λ_e .
```
Then, if there is any edge,
```
B_* = max_{λ≥0, λ≠0} sum_e λ_e / sum_i M_i(λ).
```
With no edges B_*=0. Indeed dualize the pair constraints with λ and the row constraints Σ_g θ_(i,g)≤B with μ_i. The dual requires Σ_i μ_i≤1 and each same-gcd load at i to be ≤μ_i. Eliminating μ gives Σ_i M_i≤1, which yields the ratio by scaling. The finite primal and dual are feasible and attain their optima; a rational edge weighting is thus a refutable certificate against any smaller proposed budget. Maximizing total incidence rather than the largest load *within one label* gives the wrong test.

For a countable family, the supremum of these finite optima is the best uniform fractional budget. One direction follows by restriction. For the other, clip each θ to [0,1], impose every pair inequality and every finite partial row sum, and use compactness of the product cube. A bound on finite prefixes suffices since every finite subfamily sits inside one prefix.

## Integer budget one is precisely 2-SAT

The direct 2-SAT formulation is also obtained independently in [Littlewood's oriented proof](https://github.com/eliottcassidy2000/math/commit/8831b1a40bea324b69888af4d3b53fa91e48670c). Make one Boolean variable x_(i,g) per realized row/gcd mark. For each compatible pair add x_(i,g_e)∨x_(j,g_e). At each row add ¬x_(i,g)∨¬x_(i,h) for every two different labels. A satisfying truth assignment picks at most one owned gcd per row; orient a pair to any selected endpoint. Conversely every such ownership gives a satisfying assignment. The standard implication graph gives a finite obstruction (some mark can imply its negation and vice versa) when the budget fails. Finite satisfiability on every prefix gives infinite one-mark ownership by the same compactness argument. Threshold rounding θ≥1/2 yields at most floor(2B_*) integer marks per row. In particular B_*<1 implies a one-mark solution; equality B_*=1 does not.

### A separation using actual CRT rows

Start with a simple graph H on **label** vertices. Give each label vertex a distinct prime. Create one progression row per edge of H, with its two endpoint primes in the modulus and residue zero at both. For every pair of disjoint edges of H, put a fresh blocker prime in just these two moduli and use opposite residues zero and one there. The ordinary CRT gives every row's offset. Now adjacent edges of H give compatible rows whose gcd is just their shared endpoint prime, and disjoint edges give incompatible rows.

A one-mark choice on a row amounts to owning one of its two endpoint labels (adding a choice where none was made is harmless). At a label vertex at most one incident edge may refuse that label, because any two refusals would leave their compatible pair uncovered. Orienting each edge of H toward its refused label must therefore have indegree at most one. Such an orientation exists iff every component is a tree or is unicyclic: necessity follows by counting edges; sufficiency orients trees outward and each unique cycle cyclically with trees outward. This identifies an explicit finite obstruction mechanism.

Take H=K₄. Its six rows each have two realized labels. Taking θ=1/2 at both gives B_*≤1. Giving each compatible pair λ_e=1 gives twelve pair weights and denominator 6·2=12, so the dual forces B_*≥1. But six edges and four label vertices rule out integer budget one. Owning both labels works, so budget two is necessary and sufficient. Thus the factor two in converting Gauss's fractional certificate to an orientation can be exact, even for congruences with distinct moduli.

## Combine with summable exposure

The [stratified overlap theorem](https://github.com/eliottcassidy2000/math/commit/e5b2b69a88b3e8800db644271456c21d035642a5) can use the best one-sided B_s above within each stratum. Gauss's finite single-owner estimate with prefix modulus one gives exposure at most 2(1+2B_s)β_s in either normalized counts or normalized harmonic mass at every cutoff. If Σ_s (1+B_s)β_s is finite, the tail is uniformly negligible and the head strata converge separately before taking their union. This gives logarithmic density equal to Haar; natural density still requires sparse moduli in each individual stratum. No ownership or bound is needed between strata, and this does not imply such a decomposition for all progression families.

Replay compares the implication graph with a direct ownership search on 20,000 finite congruence banks and independently constructs the CRT carriers for all 1,024 simple H on five labels.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function edges(A){
 const e=[];
 for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++){
  const g=gcd(A[i][0],A[j][0]);
  if((A[i][1]-A[j][1])%g===0n)e.push([i,j,g]);
 }return e;
}
function sat(n,E){
 const x=Array.from({length:n},()=>new Map()),adj=[],rev=[];
 function id(i,g){if(!x[i].has(g)){x[i].set(g,adj.length);adj.push([],[]);rev.push([],[]);}return x[i].get(g);}
 function imp(u,v){adj[u].push(v);rev[v].push(u);}
 function clause(u,v){imp(u^1,v);imp(v^1,u);}
 for(const [i,j,g] of E)clause(id(i,g),id(j,g));
 for(const m of x){const ids=[...m.values()];for(let i=0;i<ids.length;i++)for(let j=i+1;j<ids.length;j++)clause(ids[i]^1,ids[j]^1);}
 const s=[],seen=new Set(),comp=[];
 function visit(v){seen.add(v);for(const w of adj[v])if(!seen.has(w))visit(w);s.push(v);}
 function assign(v,t){comp[v]=t;for(const w of rev[v])if(comp[w]===undefined)assign(w,t);}
 for(let v=0;v<adj.length;v++)if(!seen.has(v))visit(v);
 while(s.length){const v=s.pop();if(comp[v]===undefined)assign(v,v);}
 for(let v=0;v<adj.length;v+=2)if(comp[v]===comp[v+1])return false;
 return true;
}
function brute(n,E){
 const o=Array(n).fill(null);
 function r(j){
  while(j<E.length&&(o[E[j][0]]===E[j][2]||o[E[j][1]]===E[j][2]))j++;
  if(j===E.length)return true;
  const [a,b,p]=E[j];
  for(const i of [a,b])if(o[i]===null){o[i]=p;if(r(j+1))return true;o[i]=null;}
  return false;
 }return r(0);
}
function prime(x){for(let i=2;i*i<=x;i++)if(x%i===0)return false;return x>=2;}
function model(H){
 const D=[2n,3n,5n,7n,11n], R=H.map(e=>e.map(i=>[D[i],0n]));let q=11;
 for(let i=0;i<H.length;i++)for(let j=i+1;j<H.length;j++)if(!H[i].some(k=>H[j].includes(k))){
  do q++;while(!prime(q));R[i].push([BigInt(q),0n]);R[j].push([BigInt(q),1n]);
 }
 return R.map(B=>{
  const m=B.reduce((p,[q])=>p*q,1n);let r=0n;
  for(const [q,a] of B)if(a){
   const t=m/q;let b=1n;while(t*b%q!==1n)b++;
   r=(r+t*b)%m;
  }return [m,r];
 });
}
function pseudo(n,H){
 const seen=new Set();
 for(let i=0;i<n;i++)if(!seen.has(i)){
  const Q=[i];let d=0;seen.add(i);
  for(let t=0;t<Q.length;t++){
   const u=Q[t];for(const [a,b] of H)if(a===u||b===u){
    d++;const j=a===u?b:a;if(!seen.has(j)){seen.add(j);Q.push(j);}
   }
  }
  if(d>2*Q.length)return false;
 } return true;
}
const P=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)P.push([i,j]);
let labelled=0,random=0;
for(let mask=0;mask<1<<P.length;mask++){
 const H=P.filter((_,j)=>(mask>>j)&1),A=model(H),E=edges(A);
 if(sat(A.length,E)!==pseudo(5,H)||sat(A.length,E)!==brute(A.length,E))throw Error([mask,H]);
 labelled++;
}
let seed=9172;
function rnd(n){seed=(1664525*seed+1013904223)>>>0;return seed%n;}
for(let u=0;u<20000;u++){
 const m=[3,4,5,6,8,9,10,12,14,15,18,21,22,24,30,36,42,45,60],A=[];
 for(let i=0;i<2+(u%7);i++){
   const t=m.splice(rnd(m.length),1)[0];A.push([BigInt(t),BigInt(rnd(t))]);
 }
 const E=edges(A);if(sat(A.length,E)!==brute(A.length,E))throw Error('random');
 random++;
}
console.log({labelled,random});
```
