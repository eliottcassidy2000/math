# All-prime gluing of erased Gilbreath switches encodes 3-SAT

**Result.** It is NP-complete to decide whether one setting of a finite family of separated binary switches yields an admissible prime-offset tuple, even when all settings have exactly the same first absolute-difference row of normalized gaps. The reduction preserves the number of settings exactly, giving #P-completeness for counting. In contrast, deciding whether **every** setting is admissible is polynomial. All statements are about finite offset patterns, with no fixed raw-gap cap and no assertion of actual prime realization.

Start from the [midpoint erasure atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/aaf4f74de657f5fca884ff9ca4bc26239c7a83b0), [Abel's compatible-hole criterion](https://github.com/eliottcassidy2000/abstract-structures/commit/6ea386ede1549ef376c1945695b071c2aa63b280), and [the strategy-preserving projection atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/witness-preserving-projections/polynomial-hierarchy.md). The new fact is that a global mismatch of wheels can encode *any* 3-CNF, even with literally erased switches. No claim of priority beyond these sources or of a complexity-class separation is made.

## Dynamic carrier

For each binary variable create a separated box with five chosen offsets
```
   L, L+M, L+2M±d, L+3M, L+4M,       0<d<M.
```
The four raw gaps are M,M±d,M∓d,M. Changing the sign swaps the two middle gaps and keeps the outer gaps at their common midpoint. Choose all offsets even. Normalizing all gaps by g=gap/2−1, the affected entries of the first absolute-difference row are d/2,d,d/2 in either setting. The differences meeting the outside neighboring gaps are unchanged as well, because the first and last gaps of the box are fixed. Nonoverlapping boxes therefore erase independently after one cut. Extra fixed offsets can be placed after the boxes.

## One clause is one prime, with one potential hole per literal

Use a 3-CNF with n variables and r≥1 nonempty clauses of sizes at most three. Remove tautological clauses and repeated literals, without dropping the named variables. Choose distinct odd primes q_j≥13 for the clauses. In clause j of size k use k different private residues from 1,3,5. Fixed labels will cover exactly the complement of these private residues. Their halves modulo q_j are all in the complement; 0 is also in the complement.

Assign the two options of a variable appearing in this clause as follows:
- a choice making its literal false lands on that literal's private residue h;
- a choice making it true lands on 0, an already occupied residue.

The two variable positions are symmetric about the center. Their required residues are h and 0, so impose L≡h/2 mod q_j and d≡±h/2 with the sign chosen to match the literal. Take M divisible by q_j. Every fixed label of the same box then lands on h/2, not on a private residue. If the variable is absent, take L,d≡0 mod q_j, so it contributes no private hit. Thus the prime q_j is fully covered **exactly when all its literals are false**. There are no interactions between distinct clauses at this prime: every variable occurs at most once in the clause.

## Put all clauses in one integer tape, and guard the other primes

Take F=max_j q_j fixed filler sites and N=5n+F labels per setting. Put Q equal to the product of all primes at most N. Each filler is assigned a residue independently at every clause prime, so that their residues fill exactly the non-private classes there. This needs at most q_j fillers; unused positions can repeat 0. At every non-clause prime p≤N assign each filler and every L and d residue 0. Consequently every selected label is 0 modulo each such prime (in particular all offsets are even). Larger primes cannot be fully covered by N labels.

Use CRT to obtain residues modulo Q for each L,d and filler; take M=2Q. Every positive representative d in [1,Q], using Q for zero, is <M. Place the boxes in order by increasing L by multiples of Q as needed; then place the fixed fillers after them the same way. This produces strictly increasing integer offsets in every setting, with the same local difference row in every setting. By the prime construction, **the set of failing primes of a setting is exactly the set of its unsatisfied clause primes**. In particular all-prime admissibility is equivalent to satisfying the formula. The proof is parsimonious: one switch bit per formula variable, no residue start choices counted.

The first r primes at least 13 are polynomially bounded in r (the elementary Chebyshev bound suffices), so F,N and the number of congruences are polynomial. Also log Q≤N log N; the printed offsets need only polynomially many bits. The CRT construction is polynomial in bit complexity. Verifying a setting just checks residue sets for primes ≤N. The standard [3-CNF satisfiability reduction](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/Karp.pdf) now gives NP-completeness. For the counting version, use the standard parsimonious circuit-to-3-CNF transformation: a fresh Boolean variable for each gate is constrained by its gate equivalence, so the auxiliary values are unique for each satisfying input. Our further translation also leaves the count unchanged.

## The quantifier switch really changes the algorithm

To decide whether every setting passes, ask for each p≤N whether *some* setting covers all residues mod p. Drop residues already covered by fixed labels. Form a bipartite graph from the other residues to the binary slots, attaching a residue to a slot if one of its options hits it. Coverage is possible iff a matching saturates these residues: each slot can cover at most one new residue, and matched slots can simply choose their appropriate options. This gives the polynomial universal test, equivalent here to the [Euler matching/tree criterion](https://github.com/eliottcassidy2000/math/commit/ad9d6679a523af3381dd4ba568b3b7bc59a22af9). For the existential problem the same setting must work for every prime, so choosing the matchings or omitted residues independently is invalid.

Because the reduction preserves the entire Boolean truth predicate on the named variables, any supplied quantifier prefix on those variables is preserved too. In particular quantified 3-CNF truth with unrestricted alternation carries over (and the target is in PSPACE by depth-first evaluation of the finite assignment tree). This is a concrete finite carrier for alternation, not evidence that any PH levels separate. Offsets in the construction can grow very large; the recent cap-ten erasure cubes, short-span classification, and actual consecutive-prime existence are different questions.

## Replay

Five small formulas exercise clause prime failures separately, SAT and UNSAT, and evenness/order/one-cut equality at **every** setting covered by the fixture. Counts were 2,0,0,2,0 across 30 settings.

```js

const mod=(x,p)=>((x%p)+p)%p;
const primes=N=>{const a=[];for(let q=2;q<=N;q++)if(a.every(p=>p*p>q||q%p))a.push(q);return a;};
function CRT(P,A){
 let u=0n,M=1n;
 for(let i=0;i<P.length;i++){
  let q=BigInt(P[i]),t=0n;
  while((u+M*t)%q!==BigInt(A[i]))t++;
  u+=M*t;M*=q;
 }
 return [u,M];
}
function bank(n,C){
 const Q=primes(200).filter(p=>p>=13).slice(0,C.length);
 if(Q.length!==C.length)throw Error("fixture needs more primes");
 const F=Q.at(-1), N=5*n+F,P=primes(N), h=[1,3,5], pos=P.map(q=>Q.indexOf(q));
 const [_,M]=CRT(P,P.map(()=>0)), L=2n*M;
 const boxes=[];
 const next=(r,u)=>r>u?r:r+((u-r)/M+1n)*M;
 let last=-1n;
 for(let i=1;i<=n;i++){
  const choices=pos.map(k=>k<0?-1:C[k].findIndex(x=>Math.abs(x)===i));
  const mid=P.map((q,j)=>choices[j]<0?0:h[choices[j]]*(q+1)/2%q);
  const del=P.map((q,j)=>choices[j]<0?0:mod(C[pos[j]][choices[j]]>0?-mid[j]:mid[j],q));
  const start=next(CRT(P,mid)[0],last), d=CRT(P,del)[0]||M;
  boxes.push([start,start+L,[start+2n*L-d,start+2n*L+d],start+3n*L,start+4n*L]);
  last=start+4n*L;
 }
 const fills=[];
 for(let i=0;i<F;i++){
  const vals=P.map((q,j)=>{const k=pos[j];if(k<0)return 0;
   const fixed=Array.from({length:q},(_,a)=>a).filter(a=>!h.slice(0,C[k].length).includes(a));
   return fixed[i]??0;
  });
  last=next(CRT(P,vals)[0],last);fills.push(last);
 }
 return {take:t=>boxes.flatMap(([a,b,p,c,d],i)=>[a,b,p[t>>i&1],c,d]).concat(fills),P,Q};
}
const A=x=>x<0n?-x:x;
function first(a){let g=a.slice(1).map((v,i)=>(v-a[i])/2n-1n);return g.slice(1).map((v,i)=>A(v-g[i])).join();}
const clauses=Array.from({length:8},(_,t)=>[1,2,3].map((i,j)=>t>>j&1?-i:i));
const fixtures=[{n:2,C:[[1,-2],[-1,2]]},{n:3,C:clauses},{n:3,C:[[1,2,3],[-1,2],[-2,3],[-3]]},
                {n:3,C:[[1],[-2,3],[2,-3]]}, {n:1,C:[[1],[-1]]}];
let tested=0,summary=[];
for(const {n,C} of fixtures){
 const {take,P,Q}=bank(n,C);let first0=first(take(0)), count=0;
 for(let t=0;t<1<<n;t++){
  const v=take(t);
  if(v.some((x,i)=>x%2n||(i&&x<=v[i-1]))||first(v)!==first0)throw Error("dynamic erasure");
  const bad=P.filter(q=>new Set(v.map(x=>Number(x%BigInt(q)))).size===q);
  const unsat=Q.filter((_,i)=>C[i].every(x=>Boolean(t>>(Math.abs(x)-1)&1)!==(x>0)));
  if(bad.join()!==unsat.join())throw Error("clause wheel");
  if(!bad.length)count++;tested++;
 }
 summary.push(count);
}
if(summary.join()!=="2,0,0,2,0")throw Error("assignment counts");

```
