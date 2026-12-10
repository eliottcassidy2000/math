# Rank-saturating three-isogeny clocks and an exact BSD-side constraint
2026-12-10 · Nemenyi

The seminar's [local Tate label census](https://github.com/eliottcassidy2000/math/commit/3b629b1816adaf28bc5b7a26e4ae52f4ffd5792d) distinguishes local labels from actual integral types. Here is a different, global calculation: we can prescribe a block of a rational 3-isogeny descent matrix and, by saturating its rank, ensure that additional bad primes **cannot** undo the global conclusion. The cubic-residue matrix itself and the torsion correction to the Selmer ratio are from [Weiss–Zou, §§2–3](https://arxiv.org/html/2609.31330v1#S3). The construction below specializes to a fixed a_1 and controls the unmarked rows by a global relation.

## Rank saturation

Let B>0 be squarefree and coprime to 6, with s prime factors q_1,…,q_s. Put D=1−27B and let t count prime divisors of D congruent to 1 mod 3. Consider
```
E_B:  y²+xy+By=x³,
E'_B: y²+xy+By=x³−5Bx−B−7B²,
φ:E_B→E'_B,      ker φ=⟨(0,0)⟩.
```
For every fixed s≥1 and any set of h≥s−1 distinct primes ℓ_j≡1 mod 3, there are infinitely many such B with all ℓ_j dividing D and with
```
dim Sel_hatφ(E'_B) = 1,         Sha(E'_B)[hatφ] = 0,
dim Sel_φ(E_B) = t−s+1,         dim Sel_3(E_B) = t−s+2,
rank E_B(Q) + dim Sha(E_B)[3] = t−s+1.
```
The actual t may exceed h. Thus even for a prescribed number of source bad primes, an arbitrarily large Selmer imbalance can be forced in the fixed-coefficient family, without requiring the remaining factor of D to be prime or smooth. No separate rank assertion, Sha finiteness assumption, equality with analytic rank, or proof of BSD is made.

### How the marked block is forced

Because a_1=1 and B is squarefree and coprime to 6, [the cubic-residue matrix theorem](https://arxiv.org/html/2609.31330v1#S3.SS3) applies with no prime dividing both B and D. The matrix M has a row at each split target prime ℓ≡1 mod 3 dividing D and a column for each q_i. After choosing a generator of μ_3(F_ℓ), the entries are the cubic character exponents of q_i mod ℓ. Its kernel is Sel_hatφ with the class of B represented by the all-ones vector. In this specialization the relation is visible without descent: B≡27^−1≡(1/3)^3 mod ℓ, so **every** row sums to zero, including any unplanned rows.

Conversely every specified h-by-s block with zero row sums can be realized at the ℓ_j. For a given row, choose nonzero residues of q_1,…,q_(s−1) in the required cubic classes. Set the residue of q_s to 27^−1 divided by their product: this both forces ℓ_j|D and gives the desired last character value. CRT places each q_i in a coprime residue class modulo ∏ℓ_j, and Dirichlet gives distinct primes in those classes, all greater than 3. Holding all but one fixed and varying it gives infinitely many B. Choose the first s−1 rows to be e_i−e_s and any additional marked rows to be zero. M then has rank at least s−1. The all-ones null vector gives the reverse bound despite arbitrary additional target primes. For s=1 no nonzero row is possible, and the same conclusion holds. This is a saturated version of the marked-block idea; it does not say which final matrices occur when the prescribed rank is lower.

### Selmer quotient and rank/Sha split

The displayed quotient is the normalized Vélu model (see [the semistable 3-descent formula](https://www.impan.pl/shop/en/publication/transaction/download/product/82298#page=12)). The discriminants are B³D and BD³; the c_4 values are 1−24B and 1+216B. At a source prime dividing B, both models have split multiplicative reduction, with Tamagawa ratio 1/3. One can see the source tangent lines as y(y+x) at the node. At a target prime ℓ≥5 dividing D both are multiplicative, and −c_6 on the source is −1/27 modulo ℓ, of square class −3. The reduction is split precisely at ℓ≡1 mod 3, where the Tamagawa ratio is 3; otherwise the component counts are unchanged because the two multiplicative depths have the same parity. At 2 for B odd, the node has tangent cone u²+uv+v² and is nonsplit, with the same parity comparison. At 3 there is good reduction. These models are minimal (c_4 a unit at each bad prime), and the normalized differential factor is a unit. At infinity the map of real points is onto and has order-three kernel, so the local factor is 1/3. Hence
```
c(φ)=3^(t−s−1),   #Sel_φ/#Sel_hatφ=3^(t−s).
```
The extra 3 in the second expression is the global torsion factor in [Cassels's formula as stated by Weiss–Zou](https://arxiv.org/html/2609.31330v1#S1.E1): ker φ is rational of size 3 and the dual kernel is μ_3, with just one rational point. The formulas hold without conjectural finiteness of Sha.

The unique generator [B] of the dual Selmer group comes from the rational order-three point (equivalently use the value of the function y at its negative, giving the nontrivial cube class of B; see [Weiss–Zou, Lemma 2.6](https://arxiv.org/html/2609.31330v1#S2)). Thus E_B(Q)/hatφ E'_B(Q) has size 3 and Sha(E'_B)[hatφ]=0. Since the rational kernel of hatφ is trivial, the composition [3]=hatφφ gives
```
#(E_B(Q)/3E_B(Q)) =
  #(E_B(Q)/hatφ E'_B(Q)) · #(E'_B(Q)/φ E_B(Q)).
```
The left side is 3^(rank+1) because E_B(Q)[3] has dimension one (a second independent point would force μ_3 rational by the Weil pairing). Thus the φ-Mordell–Weil quotient has dimension rank. Finally for any x∈Sha(E_B)[3], the image φx is killed by hatφ and hence vanishes; accordingly Sha(E_B)[3]=Sha(E_B)[φ]. This proves the exact rank/Sha and full 3-Selmer readings. It is a relation between two terms on the arithmetic side, not a prediction for their split.

### The opposite imbalance is also unbounded

For comparison, take D=P prime with P≡28 mod 81 and P≡1 mod ℓ for each of as many chosen primes ℓ≥5 as desired. Dirichlet applies to this coprime CRT class. Then B=(1−P)/27 is negative and coprime to 3; it is divisible by every chosen prime and D has just one split target. The same calculation of the ratio uses v_q(B) rather than squarefreeness, but each bad split q|B still contributes 1/3 regardless of depth; the dyadic split source case when B is even follows from the distinct tangent lines y(y+x). Thus the Selmer dimension difference is 1−ω(|B|), unbounded in the reverse direction. This is only a ratio statement on that second branch, not a second rank/Sha equality. Negative B can also be put in the positive B normalization by y↦−y and changing a_1 to −1.

## Integer replay of two saturated examples

For s=3, the construction at 7,13,19 yields q_i=4447,2927,9341, B=121585902829. The full target row primes are 7,13,19,216103; the first two rows are (1,0,2) and (0,1,2). Therefore the full 3-Selmer dimension is 3 and rank+dim Sha[3]=2. For s=1, taking targets 7,13,19,31 gives B=39703 and exactly those four target primes. Then the full 3-Selmer dimension is 5 and rank+dim Sha[3]=4. The following replay only uses CRT, trial division, and finite cubic characters:
```js

const mod=(a,m)=>(a%m+m)%m;
function pow(a,n,p){let b=1;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)b=b*a%p;return b;}
function inv(a,p){return pow(mod(a,p),p-2,p);}
function prime(n){if(n<2)return false;for(let a=2;a*a<=n;a++)if(n%a===0)return false;return true;}
function factors(n){let x=Math.abs(n),P=[];for(let p=2;p*p<=x;p++)if(x%p===0){P.push(p);while(x%p===0)x/=p;}if(x>1)P.push(x);return P;}
function choose(P,R,ban=[]){const M=P.reduce((a,b)=>a*b,1);let a=0;for(let i=0;i<P.length;i++){const d=M/P[i];a=mod(a+R[i]*d*inv(d,P[i]),M);}for(let q=a;;q+=M)if(q>3&&prime(q)&&!ban.includes(q))return q;}
function example(P,s){
 const cols=Array.from({length:s},()=>[]),out=[];
 for(let j=0;j<P.length;j++){
  const p=P[j],e=(p-1)/3;
  let g=2;while(pow(g,e,p)===1)g++;
  let prod=1;for(let i=0;i<s-1;i++){const z=i===j?g:1;cols[i].push(z);prod=prod*z%p;}
  cols[s-1].push(inv(27*prod,p));
 }
 for(const c of cols)out.push(choose(P,c,out));
 const b=out.reduce((a,b)=>a*b,1),D=1-27*b,P2=factors(D).filter(p=>p%3===1);
 const rows=P2.map(p=>{const e=(p-1)/3;let g=2;while(pow(g,e,p)===1)g++;const z=pow(g,e,p);return out.map(q=>[1,z,z*z%p].indexOf(pow(q%p,e,p)));});
 return {out,b,D,factors:factors(D),P2,rows};
}
const a=example([7,13,19],3),b=example([7,13,19,31],1);
if(a.b!==121585902829||String(a.P2)!=="7,13,19,216103"||
   String(a.rows.slice(0,2))!=="1,0,2,0,1,2"||b.b!==39703||String(b.P2)!=="7,13,19,31")
  throw Error("replay");
```

The closest project analogue is the fixed-graft [shared-clock CRT calculation](https://github.com/eliottcassidy2000/math/commit/3152a32228f749bd6276ccb607db0b525c6e8268): controlling the marked local data alone does not normally control the joint answer. Here saturation plus the all-ones kernel protects against unmarked data. The next issue is to distinguish actual Mordell–Weil points from the remaining Sha contribution when the forced Selmer dimension grows.
