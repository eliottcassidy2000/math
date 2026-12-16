# Exact prime-power cleanup menus for named Newton jets

The [cubic/all-grade hitting-set construction](https://github.com/eliottcassidy2000/math/blob/d2d8d44d789eb361550164f1aa1dfae007119578/research/gilbreath-cubic-named-jet-cleanup-realizes-hypergraph-transversals.md) treats each prime as present or absent. The [successor dictionary](https://github.com/eliottcassidy2000/math/blob/437147388354e84d22225753fd81020e399d34a2/research/gilbreath-all-grade-named-newton-cleanup-successor-obstruction.md) instead permits an exact classification of multilevel menus. This is an integral analogue of retaining a phase rather than reducing a residue test to a single bit, as in the [prime-root histogram card](https://github.com/eliottcassidy2000/abstract-structures/blob/4e4818704a1fb8ca08f0cc6711c22bdd59fc8c8c/concepts/marked-integral-lattice/odd-prime-phase-histogram-and-ternary-sextic.md).

**Theorem.** Fix grade r≥3, distinct primes p_i>r and initial exponents e_i≥1. For each named candidate v prescribe a singleton residual exponent k_iv∈{0,…,e_i}. This entire table is realizable by arbitrarily widely separated first-jet centers with a selectable second jet at each candidate and first-only auxiliary centers, with initial quotient cyclic of order M=∏p_i^e_i, **iff** each prime's row contains at most r−2 distinct positive entries (counting e_i if it occurs). For any selected set J the quotient remains cyclic and has order ∏p_i^{min({e_i}∪{k_iv:v∈J})}. No other primes occur.

## Local invariant and sharp upper bound

Write E(x)=(binom(x,0),…,binom(x,r−1)). Selecting the second jet adds E(x+1)−E(x), equivalently E(x+1) when E(x) is already available. At p>r the Newton basis changes invertibly to the monomial basis. A nonzero cyclic p-primary quotient has rank deficiency one modulo p, so the initial addresses occupy exactly r−1 residues. Pick representative addresses a_0,…,a_(r−2) of these residues. Their first r−1 rows form a unit Vandermonde. Replacing the last row by evaluation of f(X)=∏(X−a_j) and eliminating the first r−1 rows shows that the p-index exponent is the minimum of v_p(f(x)) over all available addresses. Thus every initial address in residue a_j is congruent to a_j modulo p^e. Two candidates in the same old residue have successors congruent modulo p^e, so their clipped valuations min(e,v_p(f(x+1))) coincide. At least one of the r−1 residues has successor outside the set: a nonempty proper subset of the p-cycle cannot be successor-invariant. Its residual is zero. Consequently at most r−2 distinct positive residuals are possible. The same formula yields the subset minimum and keeps the quotient cyclic.

## Construction attaining the bound

At p_i^e_i arrange the r−1 representatives d_0,…,d_(r−2) in the residues 0,…,r−2 modulo p_i, with d_0=0. Assign each positive singleton level k to a different transition j→j+1 (j<r−2). Recursively set
```
d_(j+1) = d_j+1+p_i^k   if the assigned k is <e_i;
d_(j+1) = d_j+1          for k=e_i or an unused transition,
```
all taken modulo p_i^e_i. The associated address for a positive level k is d_j; for level zero it is d_(r−2). Every representative is supplied by a first jet (0 by the progressions below and the others by r−2 auxiliary centers). CRT realizes these residues independently at every candidate and auxiliary. Only the candidate centers are designated selectable.

Take two additional r-term first-only progressions, starting at multiples of M, with strides D·M and (D+1)·M for a large positive integer D. Their two maximal Newton determinants are precisely (D·M)^{binom(r,2)} and ((D+1)·M)^{binom(r,2)} by the Vandermonde formula: the product of index differences cancels the product of factorials. Their gcd excludes all unintended primes, including primes ≤r. At each assigned prime all first jets satisfy f(x)≡0 mod p_i^e_i, and a stride with multiplier prime to p_i supplies two points in residue zero at exact distance valuation e_i. Together with one point per other residue this gives exact initial exponent e_i. In the construction the local successor of d_j is at prescribed distance from d_(j+1); no other factor of f is divisible by p_i. The terminal successor has valuation zero. Translations by multiples of M preserve all congruences; choose disjoint, widely spaced intervals for the progressions, auxiliary sites and candidate centers. The invariant-factor claim follows since every local quotient is cyclic and all unassigned primes vanish.

Grade four can therefore retain two positive levels per prime, not three. The obstruction is a count of available successor transitions, not a bound on how high their p-adic valuations can be. This theorem prices formal integral columns. It does not give bounded repair coefficients, correct physical signs on a frozen board, or a statement about consecutive primes.

## Exact grade-four replay

The columns of the following table correspond to 5, 7, 11, with initial valuations (2,3,2). The rows are the four candidate sites. The replay checks all sixteen menus and the gcd of leading three-row minors, certifying cyclicity independently of the proof.

```js
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a<0n?-a:a};
const prod=a=>a.reduce((x,y)=>x*y,1n);
const r=4,P=[5n,7n,11n],E=[2,3,2],K=[[0,2,2],[1,0,1],[2,3,0],[1,2,1]];
const Q=P.map((p,i)=>p**BigInt(E[i])),M=prod(Q);
const L=E.map((_,i)=>[...new Set(K.map(k=>k[i]).filter(k=>k>0))].sort((a,b)=>a-b));
const R=L.map((l,i)=>[0n,1n+(l[0]<E[i]?P[i]**BigInt(l[0]):0n),0n]);
R.forEach((d,i)=>{d[2]=d[1]+1n+(L[i][1]<E[i]?P[i]**BigInt(L[i][1]):0n);});
const crt=x=>x.reduce((a,t,i)=>{let b=M/Q[i],j=1n;while(b*j%Q[i]!==1n)j++;return (a+b*j*t)%M},0n);
const A=[0n,2n,4n,6n,8n,11n,14n,17n].map(x=>x*M);
const B=[1,2].map(j=>crt(R.map(d=>d[j]))+BigInt(20+j)*M);
const C=K.map((row,v)=>crt(row.map((k,i)=>R[i][k===0?2:L[i].indexOf(k)]))+BigInt(24+v)*M);
const out=[];
for(let m=0;m<16;m++){
  const X=[...A,...B,...C,...C.flatMap((x,i)=>m>>i&1?[x+1n]:[])];
  let g=0n,h=0n;
  for(let a=0;a<X.length;a++)for(let b=a+1;b<X.length;b++)for(let c=b+1;c<X.length;c++){
    const t=(X[b]-X[a])*(X[c]-X[a])*(X[c]-X[b]);
    h=gcd(h,t/2n);
    for(let d=c+1;d<X.length;d++)g=gcd(g,t*(X[d]-X[a])*(X[d]-X[b])*(X[d]-X[c])/12n);
  }
  const want=prod(P.map((p,i)=>p**BigInt(Math.min(E[i],...K.flatMap((k,j)=>m>>j&1?[k[i]]:[])))));
  if(g!==want||h!==1n)throw Error(String([m,g,h,want]));
  out.push(String(g));
}
console.log(out.join(', '));
```
