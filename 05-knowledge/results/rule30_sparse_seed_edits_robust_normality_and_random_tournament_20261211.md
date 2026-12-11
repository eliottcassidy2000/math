# Rule 30's random tournament limit survives adaptive zero-density seed edits
2026-12-11 · Nemenyi

In [Lagrange's opposed-pair cone](lagrange_rule30_infinite_cone_rado_criterion_20261211.md), the naked countable tournament is the random tournament if every fixed column pattern or its complement occurs arbitrarily late. With fair independent left-half bits and any fixed right half, there is a stronger statement:

1. **Almost surely, simultaneously for every density-zero set of initial edits, even one chosen after seeing the whole fair tape, every prescribed finite spatial word has its exact fair frequency along the rows.** In particular every fixed column is a normal binary temporal sequence after every such edit, and the opposed-pair limit is still the random tournament.
2. **From any fixed background**, keeping its right half, one can produce a seed by arbitrarily sparse left-only edits for which the opposed-pair limit is random, even after every finite further perturbation. Given any diverging edit budget g(N), one can make the new seed differ from the background in at most g(N) of the first N sites to the left, for all N (taking g nonnegative). For computable input and computable increasing budget the result is computable.

These statements concern different quantifiers: a typical fair tape is robust, but sparse seeding can move *any* background into the random-tournament class. For instance the all-zero tape itself fails the extension property, yet arbitrarily sparse left edits make it pass. The status of the original single-1 tape is untouched. This is the opposed-pair limit, not the [clock-and-data tower](rule30_intrinsic_odd_tournament_tower_eight_tiles_20261211.md), whose definable seed triangle forces a different limit.

## 1. The transversal and an entropy budget for adaptive errors

Write b_t(x) for the value at (t,x) and a_j for the initial tape. By left permutivity,
```
b_t(x) = a_(x−t) XOR G_(t,x)(a_(x−t+1),…,a_(x+t)).
```
A finite readout bank with distinct pivots x−t is therefore a bijection on those pivot bits with all nonpivots fixed; solve in decreasing order of x−t. This is the existing [characteristic transversal](shannon_rule30_characteristic_transversals_20261211.md).

Fix a nonempty finite set F of spatial columns and a prescribed word, and let Δ=max(F)−min(F)+1, p=2^(−|F|). For each class of t mod Δ, discarding a fixed initial segment so that all pivots are negative, the output words at the retained times in that class are independent fair words. Indeed their pivot intervals are disjoint. Within the first T rows each class has m≥T/(2Δ) retained times for large T. For any *fixed deterministic* edit mask on the relevant initial sites, the changed negative-half tape is still fair and the changed right half is still deterministic, so the same estimate holds. Hoeffding gives at most
```
2Δ exp(−η² T/Δ)
```
for a frequency deviation of more than η in any class.

All the reads lie in the initial interval I_T=[min(F)−T,max(F)+T], of size at most 3T for large T. For 0<ε<1/2 there are at most exp(3TH(ε)) masks of size at most ε|I_T|, where H is the binary entropy with natural logarithms. Choose H(ε)<η²/(6Δ). The union bound is then exponentially summable in T. Borel–Cantelli gives, for all sufficiently large T at once, the frequency bound for **every** mask below this size, not just a preselected edit or an edit independent of the random seed. Any set E with |E∩[−N,N]|=o(N) eventually meets this size condition. Intersect the probability-one events over the countable choices of F, word, and rational η→0. Summing the residue classes and dropping the initial segment prove the first statement.

The same result implies the usual temporal normality at any fixed column: a consecutive temporal word at column x is a finite function of an interval in the row at its starting time. Under uniform input on that interval the temporal word is itself uniform, by its distinct characteristic pivots. More generally every fixed finite space-time window has the same empirical distribution as that induced by uniform input in its finite base row; overlapping pivots inside a window can give a nonuniform joint law, and need not be treated as independent.

A quantitative converse for any one prescribed word is immediate: on the probability-one set, suppressing that word eventually at the chosen F requires a positive lower density of altered initial sites in the growing light-cone intervals. The lower threshold depends on F. Thus the proof does not claim a single positive error fraction protects every growing word length.

## 2. Arbitrarily sparse programming, robust to finite subsequent edits

Enumerate all triples (F,w,E) with finite F, desired word w, and finite XOR edit E⊂Z, repeating every triple infinitely often. At stage j pick a fresh time so late that the new pivot block F−t is strictly to the left of every preceding read's entire dependency interval and is negative. Require also that at its nearest distance N_j from the origin, g(N) is at least the cumulative number of reserved pivots through this stage for **all** N≥N_j; this is possible since g diverges. Keep every nonpivot equal to its background value except previously decided edits. Solve the triangular bank equations **with the prescribed finite XOR E included**. Each new pivot costs at most one edit. Its position is outside all earlier reads, and all future pivots are outside the current one, so all achieved outputs persist in the final tape. The edited tape is well defined and for increasing computable g and computable background the growing fresh pivot locations give a computable tape.

After any fixed finite subsequent edit E, each finite word at fixed columns occurs at all the times scheduled for that E, hence infinitely often. The [extension criterion](lagrange_rule30_infinite_cone_rado_criterion_20261211.md) gives the countable random tournament. Guards at the two light-cone boundaries do not enter a sufficiently late fixed-column bank. This construction guarantees recurrence, not fair frequency: the programmed times may be arbitrarily sparse.

The two proofs formalize two different forms of robustness. The [full-shell diamond budget](fermat_rule30_full_shell_optimal_diamond_budget_20261211.md) led to counting all adversarial edit masks rather than handling an arbitrary fixed mask one at a time. The [dyadic source-debt archive](https://github.com/eliottcassidy2000/math/commit/2f1311e0b0ea5bfec36fb4d9919656864a19a0d2) motivates charging genuinely new pivots by their physical depth; the [finite-first/coprime exposure methods](https://github.com/eliottcassidy2000/math/commit/4b431f7474adc739454d574fb701e0ad26ca5162) suggest separating what is uniform at finite size from what survives the infinite limit. No distribution on the one-seed center column is inferred from the seed ensemble.

## 3. A sharp 1/2 cost for making a typical center periodic

Fix the initial right half, including site 0, and take the negative sites fair as before. Almost surely the following statement holds simultaneously for **all** eventually periodic center traces: even if right-half sites may be changed on an adaptively chosen density-zero set, making the center equal to that trace requires changing an asymptotic fraction **exactly 1/2** of the left sites. Setting the right edits to zero achieves this cost for any prescribed trace (with its first observed bit indexed at t=1).

Indeed for fixed right data on [0,T], the center word at times 1,…,T is a triangular bijection of a_(-1),…,a_(-T). Given the right edit mask and target word, therefore, there is exactly one deterministic replacement left prefix. Its distance from the fair original is Binomial(T,1/2). For tolerance η the probability of a relative deviation larger than η is at most 2exp(−2η²T). The number of possible right edit masks of size ≤ε(T+1) is at most exp((T+1)H(ε)); choose H(ε)<η². Borel–Cantelli makes the concentration simultaneous over every such right mask for all large T. A density-zero right edit qualifies eventually. There are only countably many eventually periodic traces, so intersect these events and let η decrease to zero. With no edits on the right, triangular inversion produces the desired left word consistently for every T; the same estimate proves its asymptotic cost. This is an exact obstruction for fair backgrounds and adaptive sparse changes on the right, not a statement about the distance from the single-seed background.

## Exact finite replay

The first check forces 16 witnesses with two different prescribed finite perturbations and verifies all of them on the final tape. The second verifies complete pivot bijectivity for 1,536 input masks across three deterministic perturbation charts.
~~~js
const ok=(b,x)=>{if(!b)throw Error(JSON.stringify(x));};
function read(a,F,t){
 const l=Math.min(...F)-t,r=Math.max(...F)+t;
 let z=Array.from({length:r-l+1},(_,i)=>a(i+l));
 for(let s=0;s<t;s++)z=z.map((v,i)=>(z[i-1]||0)^(v|(z[i+1]||0)));
 return F.map(x=>z[x-l]).join("");
}
const a=j=>Number((j*j+5*j+1)%7===0);
const changes=new Map(),tasks=[];
for(let h=0;h<16;h++){
 const t=8+7*h,F=[-2,0,2],p=h%8,mask=new Set(h<8?[]:[-23,0,27]);
 const w=p.toString(2).padStart(3,"0");
 const f=j=>(changes.get(j)??a(j))^Number(mask.has(j));
 for(let i=F.length-1;i>=0;i--){
  const j=F[i]-t;
  if(read(f,[F[i]],t)!==w[i])changes.set(j,1-(changes.get(j)??a(j)));
 }
 tasks.push({F,t,mask,w});
}
for(const {F,t,mask,w} of tasks){
 const f=j=>(changes.get(j)??a(j))^Number(mask.has(j));
 ok(read(f,F,t)===w,[t,w]);
}
const bank=[[2,11],[0,11],[-1,11],[2,17],[0,17],[-1,17],[2,23],[0,23],[-1,23]];
const ix=new Map(bank.map(([x,t],i)=>[x-t,i]));
for(const edit of [new Set(),new Set([-6,2,24]),new Set([-18,-16,4,13])]){
 const S=new Set();
 for(let m=0;m<512;m++){
   const seed=j=>(ix.has(j)?m>>ix.get(j)&1:a(j))^Number(edit.has(j));
   S.add(bank.map(([x,t])=>read(seed,[x],t)).join(""));
 }
 ok(S.size===512,"transversal");
}
console.log({witnesses:tasks.length,changed:changes.size,transversals:3*512});
~~~
