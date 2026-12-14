# Counting exact forest scores modulo a prime power

The [repeated-forest integer ledger](https://github.com/eliottcassidy2000/math/blob/e6329a910cdd70c0bcd3729e2a034da55dcdf08f/research/erdos600_exact_score_repeated_forest_grammar_fixed_parameter_20261214.md) decides existence without unfolding the forest. Counting its feasible ledgers does not count the actual labeled moves. Here is a different compression for **move counts modulo p^a** when repetition multiplicities are sparse in base p. It keeps every balance and score coefficient simultaneously. It handles arbitrary binary physical sizes and frozen-neighbor marks.

## The sharp prime-power read of one repeated packet

Let F be an integer Laurent polynomial in the marks (in this case balance and score), let p be prime, a≥1, and e≥0. Put b=min(e,a−1). Then
$$
F(z)^{p^e} \equiv F(z^{p^{e-b}})^{p^b}\pmod{p^a}.
$$
Here z can be a tuple and exponent scaling acts on every mark. At a=1 this is the same generating-function mechanism as [Lucas's theorem](https://devel.isa-afp.org/browser_info/current/AFP/Lucas_Theorem/outline.pdf#page=1). For the full statement, rotate the p^e factors. A choice of terms in the factors contributes the same weighted monomial throughout its orbit. Every orbit with size at least p^a vanishes modulo p^a. The other choices are exactly the words of period dividing p^b, i.e., p^{e-b} identical copies of a word of length p^b. To make the word argument literal, replace each coefficient by its nonnegative residue modulo p^a and use that many distinct decorated copies of its monomial, each with unit weight. Surviving decorated words are exactly the words on the right-hand side; each contributes the same scaled monomial. No hypothesis about support size or degree is needed.

The p^{a−1} retained slots for e≥a−1 are sharp for this freeze-by-period operation. When a≥2 the coefficient of z^{p^{e-a+1}} in (1+z)^{p^e} has valuation exactly a−1, because
$$
\binom{p^e}{p^r}=p^{e-r}\binom{p^e-1}{p^r-1},\qquad r=e-a+1,
$$
and the latter binomial factor is a unit: over F_p, (1+z)^{p^e-1} is the alternating geometric sum up to degree p^e−1. Freezing to period p^{a−2} would make all exponents multiples of p^{e-a+2} and erase this nonzero coefficient. Thus using only one representative per power block generally fails at a>1.

## Recursive replacement and exact score

A type i has original size s_i, frozen weight f_i, allowed states a_i∈{−1,0,1}, and multiplicity m_ij of each child type j. The types are acyclic; root multiplicities are R_i. For one occurrence of i, conditioned on parent state u and parent type h, the mark of choosing state v adds balance v and score
$$
f_i v+s_i u+s_h v+uv.
$$
At a root omit the three incoming-edge terms. The conditioned polynomial is a sum over v of this monomial times the product of the children’s conditioned polynomials raised to m_ij. The root polynomials similarly have powers R_i. This is the literal generating function of distinct labeled moves, not of orbits or of transition ledgers.

Split any multiplicity m=Σ_e c_e p^e into disjoint factor blocks and apply the packet congruence to each. A digit c_e now gives c_e p^b representative occurrences with both marks multiplied by p^{e-b}. Descend recursively, multiplying scales on successive edges. Charge an incoming edge at its child, with the **child's cumulative scale**, not the parent's. It represents the actual multiplicity of such edges across the block. At each step the conditional polynomial is replaced by a congruent one, so state choices and polynomial multiplication preserve the full congruence. The same argument applies to repeated separator bags with bounded width: attach the local charging marks to the bag that owns them and condition on the incoming separator assignment.

If there are d types and every m_ij and R_i has base-p digit sum ≤S, each representative vertex has at most d·S·p^{a−1} representative children, and there are at most that many representative roots. The depth is at most d. Thus the representative forest has at most Σ_(j=1)^d (d S p^{a−1})^j vertices. Enumerating its ternary states and summing the target residues takes a function of (d,S,p,a) times a fixed polynomial in the binary input length; the scale products are kept in binary. For example 2^1000 identical children require one representative mod 2 and four mod 8, with scaled charges. This is **not** an algorithm parameterized only by alphabet size, and a zero residue does not imply there is no exact move. General binary multiplicities can have large digit sums.

## Independent check and archive connection

The [erased-dyadic and borrow-cap ledger](https://github.com/eliottcassidy2000/math/blob/a0dca28c7bb0eb0104a46f222d5192395a0fcb3d/05-knowledge/results/heraclitus_dyadic_erasure_prime_exponent_cap_zero_sum_digits_20261211.md) similarly separates a prime-power read from lower precision. Here the information lost is orbit length, not a bounded interval of borrow positions. The distinction matters: the live representative budget grows as p^{a−1} even with a one-digit repetition factor.

The replay compares literal unfolded products to weighted representative products over 270 complete balance/score maps and 72,945 support-cell comparisons for p∈{2,3,5} and a∈{1,2,3}.

```javascript
function run() {
 let seed=913,rand=n=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)%n);
 function add(A,b,q,v,mod) {
  let key=b+","+q;
  A.set(key,((A.get(key)||0n)+v)%mod);
 }
 function mul(A,B,mod){
  let C=new Map();
  for(const [x,a] of A)for(const [y,b] of B){
   const [u,v]=x.split(",").map(BigInt),[s,t]=y.split(",").map(BigInt);
   add(C,u+s,v+t,a*b,mod);
  }
  return C;
 }
 function distribution(T,R,p,a,fold) {
  const P=BigInt(p),mod=P**BigInt(a);
  const unit=()=>new Map([["0,0",1n]]);
  function groups(m){
   if(!fold)return [[m,1n]];
   let out=[],e=0;
   while(m){
    let q=Math.min(e,a-1);
    out.push([(m%p)*p**q,P**BigInt(e-q)]);
    m=Math.floor(m/p);e++;
   }
   return out;
  }
  function section(i,parent,weight) {
   let A=new Map(),f=T[i];
   for(const b of f.list){
    const edge=parent===null?0n:
       BigInt(parent.size*b+f.size*parent.sign+b*parent.sign);
    let B=new Map();
    add(B,weight*BigInt(b),weight*(edge+BigInt(f.frozen*b)),1n,mod);
    for(let j=i+1;j<T.length;j++)
      for(const [count,scale] of groups(f.children[j]||0)){
       if(count){
        const C=section(j,{size:f.size,sign:b},weight*scale);
        for(let l=0;l<count;l++)B=mul(B,C,mod);
       }
      }
    for(const [x,c] of B){
     const [u,v]=x.split(",").map(BigInt);add(A,u,v,c,mod);
    }
   }
   return A;
  }
  let A=unit();
  for(let j=0;j<T.length;j++)
   for(const [count,scale] of groups(R[j])){
    if(count){
     const C=section(j,null,scale);
     for(let l=0;l<count;l++)A=mul(A,C,mod);
    }
   }
  return A;
 }
 let maps=0, cells=0;
 for(let i=0;i<60;i++){
  const d=2+rand(3),T=Array.from({length:d},(_,j)=>({
   size:2+rand(5),frozen:rand(5),list:i%3===0?[-1,1]:[-1,0,1],
   children:Array.from({length:d},(_,l)=>l>j?(l===j+1?rand(5):rand(2)):0)
  }));
  const R=Array.from({length:d},(_,j)=>j===0?1+rand(4):rand(2));
  const unfolded=Array(d).fill(0);
  for(let j=0;j<d;j++){unfolded[j]+=R[j];for(let l=j+1;l<d;l++)unfolded[l]+=unfolded[j]*T[j].children[l];}
  if(unfolded.reduce((a,b)=>a+b,0)>13) continue;
  for(const p of [2,3,5])for(const a of [1,2,3]){
   const A=distribution(T,R,p,a,false),B=distribution(T,R,p,a,true);
   for(const x of new Set([...A.keys(),...B.keys()])){
    if((A.get(x)||0n)!==(B.get(x)||0n))throw Error("residue mismatch");
    cells++;
   }
   maps++;
  }
 }
 return {maps,cells};
}
console.log(run());
```
