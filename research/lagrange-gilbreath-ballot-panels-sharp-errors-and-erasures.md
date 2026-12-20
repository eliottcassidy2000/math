# Sharp work and depth for anonymous panels with errors and erasures

[The ballot panel construction](https://github.com/eliottcassidy2000/abstract-structures/blob/5a09ddc75647d01e45bd88a270faf403765e4e15/abstract-concepts/gilbreath-anonymous-ballot-panels-sharp-depth-and-work.md) optimizes count, depth and total work for exact anonymous laws. [The local noise estimate](https://github.com/eliottcassidy2000/math/blob/2f4889c6c76b0b88742a5f7074b5660d551af4e8/research/nemenyi-gilbreath-ballot-panels-optimal-depth-and-total-draws.md) concerns small numerical errors. Here a whole count law can be arbitrarily wrong or erased, and all panels are fixed in advance.

For n≥1 holes put m=floor(n/2), L=binom(n,m), q=2e+s for e wrong panels and s located erasures. Then the sharp simultaneous minimum is:

- L+q panels;
- maximum depth m;
- total work m(L+q)−sum_(j=0)^(m−1) binom(n,j).

Equivalently, for each 1≤j≤m, exactly L+q−binom(n,j−1) panels need depth at least j in an optimum attaining every bound. The model permits arbitrary known single-hit probabilities at each step. The added panels below need not target just one hole.

## Lower bound

Any surviving set after q deletions must distinguish all early laws, or two laws giving identical reports there can be made indistinguishable by erasing s differences and splitting the remaining differing positions between the two e-error budgets. In inclusion coordinates, a row on the middle slice from depth <j lies in the degree-(j−1) space of dimension binom(n,j−1). If there are fewer than L+q−binom(n,j−1) higher rows, delete up to q of those higher rows, then any needed others. The middle-layer rank falls below L. A sufficiently small null perturbation of an interior law supported on the middle inclusion layer gives the two distinct probability laws. The ordinary dimension bound yields L+q total panels, and summing these depth inequalities gives work.

## Upper bound

Start with the L ballot panels. On each kth inclusion layer some subset of those original panels is a basis. Add q panels of depth m, each repeating its own fixed single-hit distribution b for all m steps, with b chosen in the open simplex b_i>0, sum b_i<1. Such a row is (1−sum_(i in T)b_i)^m on the k-subsets T. As b varies, these rows span the whole layer: the coefficient of the squarefree monomial in b indexed by any A of size d≤m is a nonzero constant times 1[A⊆T]. These inclusion rows of degree at most m span by the same Bier-basis argument as for the ballot panels. A polynomial vanishing on the open simplex vanishes identically, so the coefficient argument also proves the full span with strictly positive rates.

After q deletions, if r ballot panels were lost, r added panels remain. On any layer the surviving ballot rank loses at most r. There is therefore a nonzero minor polynomial for a successful completion by those added panels, because a row drawn from this open family can extend any proper subspace. There are finitely many choices of survivors and layers, so choose one positive rational tuple of added rates outside the union of the zero conditions. This yields simultaneous full rank after any q deletions, and hence corrects e wrong laws and s erased laws. Decoding can take the unique early law agreeing with at least the required number of non-erased reports. No uniform small-error conditioning is asserted.

## Exact four-hole witness

The six ballot panels use seven steps with hit probability 1/2 at the targeted hole. Add two panels, each of depth two, with rates (7,4,6,2)/32 and (4,1,2,7)/32. Every six of these eight whole laws recover the named distribution. Thus one wrong panel costs eight panels and eleven total steps. Dropping either added panel gives the seven-panel, nine-step one-erasure design.

The integer middle-layer matrices (and every other nontrivial layer) for all 28 six-panel selections have full column rank modulo 1,000,003, hence also over Q. The rows below are rescaled by harmless factors of four for ballot panels and 32² for the added panels.
~~~js
const P=1000003, norm=x=>((x%P)+P)%P;
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
function pow(a,n){let r=1;while(n){if(n&1)r=r*a%P;a=a*a%P;n>>=1}return r;}
function rank(A){const G=[];for(let r of A){r=r.map(norm);for(let i=0;i<r.length;i++)if(r[i]){
 if(G[i]){const x=r[i];r=r.map((v,j)=>norm(v-x*G[i][j]));}
 else{const x=pow(r[i],P-2);G[i]=r.map(v=>v*x%P);break;}
}}return G.filter(Boolean).length;}
const ballot=[0,2,4,8,10,12], rates=[[7,4,6,2],[4,1,2,7]];
let checks=0;
for(let y=0;y<256;y++)if(pop(y)===6)for(let k=1;k<=4;k++){
 const C=Array.from({length:16},(_,x)=>x).filter(x=>pop(x)===k),A=[];
 for(let i=0;i<8;i++)if(y>>i&1)A.push(i<6?C.map(x=>2**(2-pop(x&ballot[i]))):
 C.map(x=>(32-rates[i-6].reduce((a,v,j)=>a+((x>>j&1)?v:0),0))**2));
 if(rank(A)!==C.length)throw Error("rank");checks++;
}
if(checks!==112)throw Error("coverage");
~~~

This is a synthetic phase-law readout, not a way to choose nonuniform hit rates for ordinary CRT primes or bound gaps between primes.
