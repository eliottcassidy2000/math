# Both one-sided degree thresholds for alternating polynomial probes

December 12, 2026. [Euler's alternating-table observation](https://github.com/eliottcassidy2000/abstract-structures/commit/d300012c0d6cf7d4e5c7a2f9d0bcc3256c148b6e) compares a deterministic degree budget to randomized global row parities. The opposing one-sided error convention has an equally exact, generally different degree budget. The right invariants are the largest minimal certificates, not the smallest witnesses.

For a nonconstant monotone Boolean function f, let d₊ be the largest size of an inclusion-minimal true support. Let d₋ be the analogous number for the monotone dual f*(y)=1−f(1−y). For randomized adaptive queries to multilinear polynomials over F₂, each of degree at most d, and with q queries on each branch:

- No false acceptances and positive acceptance probability at every yes input requires qd≥d₊.
- No false rejections and positive rejection probability at every no input requires qd≥d₋.
- At degree d₊, respectively d₋, a constant number of nonadaptive probes suffices for bounded one-sided error. Each threshold is exact for a single probe with success probability at least 1/2 on the nontrivial side.

In the rectangular OR-of-A row ANDs of width B, d₊=B and d₋=A. At fixed degrees, these polarities can have arbitrarily different costs. The theorem concerns an abstract probe model, not the resources needed to implement a general probe from individual bits or a separation of ordinary PH.

## Exact monomial support

Consider any polynomial P accepting only yes inputs. On a false support S, every subset of S is false by monotonicity, so all those evaluations of P vanish. Möbius inversion on the Boolean cube implies that the coefficient of the monomial x_S is zero. Conversely if every monomial of P contains a true support, P vanishes on every false input. Thus the vector space of such polynomials consists exactly of polynomials with monomials indexed by true supports.

Now choose a minimal true S of size d₊. Evaluating P at 1_S uses only the coefficient of x_S: every smaller support is false. Any successful one-sided transcript at that input therefore needs degree at least d₊. After fixing its random coins, a depth-q adaptive polynomial-query tree represents its output by summing accepting path indicators; each is a product of at most q polynomials or their complements. Degree is at most qd. For strict zero error only almost surely over randomness, the finite Boolean domain lets us discard a single null set of coins for all inputs; there is still some good run accepting 1_S. The lower bound follows. The dual bound applies to the rejecting indicator after the change x=1−y.

For the upper bound take a random parity of the monomials of all minimal true supports. At each true input at least one summand evaluates to one, so it gives an unbiased bit; at each false input the output is identically zero. For the dual, take a random parity of the minimal zero certificates in the deficiency bits y. In the A-by-B table these are the A-way transversal monomials, one chosen position per row: if any row is full they all vanish, and otherwise at least one is one. This is the dual of random row-conjunction parity, not the same construction.

## Read-once trees make the random polynomial succinct

For a monotone read-once AND–OR tree, one can avoid listing exponentially many certificate monomials. Work in F_(2^k) with field size at least four times the number of tree nodes. Start from leaf bits. Replace AND by product and OR by a random independent field-linear combination of its children's values. Each false node has value identically zero. Conditional on its true children being nonzero, a true OR node fails with probability at most 1/|field|; true AND nodes do not fail in that circumstance. A union bound in bottom-up order shows that a true root is nonzero with probability at least 3/4. A fresh uniform F₂-linear projection of its field value to one bit detects a nonzero value with probability 1/2. Repeat a constant number of times.

The degree at an AND is the sum of child degrees, and at an OR is at most their maximum. These are exactly the recursions for the maximum minimal-certificate size on disjoint child variables. Field operations and the final projection give a polynomial-size description of each requested probe. This addresses its description cost, not the acquisition cost of a physical trace. Use the dual tree for the other polarity. For a regular alternating tree the two degree thresholds are therefore products of fan-ins on opposite layers. By contrast the exact deterministic Boolean polynomial has its full-leaf monomial with coefficient one (induct through AND and OR on disjoint children), so exact degree budget is at least the whole leaf count.

## Exact small replay

Check all 23 nonconstant monotone functions of one through three variables and both polarities. Enumerate every supported one-sided polynomial as a truth table, invert it, and verify the thresholds and monomial support.

```js
function verify(){
let total=0;
for(let n=1;n<=3;n++){
 const N=1<<n;
 for(let f=1;f<(1<<N)-1;f++){
  const bit=(x,i)=>(x>>>i)&1;
  const sub=(x,y)=>(x&y)===x;
  const pop=x=>x?1+pop(x&(x-1)):0;
  const work=F=>{
   const T=Array.from({length:N},(_,x)=>bit(F,x));
   const mins=T.flatMap((v,x)=>v&&!T.some((w,y)=>w&&x!==y&&sub(y,x))?[x]:[]);
   let D=Math.max(...mins.map(pop));
   const best=Array(N).fill(Infinity);
   for(let p=1;p<(1<<N);p++){
    const V=Array.from({length:N},(_,x)=>bit(p,x));
    if(V.some((v,x)=>v&&!T[x]))continue;
    const coeff=V.slice();
    for(let b=0;b<n;b++)for(let x=0;x<N;x++)if(x&(1<<b))coeff[x]^=coeff[x^(1<<b)];
    if(coeff.some((c,x)=>c&&!T[x]))throw Error("ideal");
    const d=Math.max(...coeff.flatMap((c,x)=>c?[pop(x)]:[]));
    for(let x=0;x<N;x++)if(V[x])best[x]=Math.min(best[x],d);
   }
   if(Math.max(...best.filter((_,x)=>T[x]))!==D)throw Error("threshold");
  };
  if(Array.from({length:N},(_,x)=>x).some(x=>bit(f,x)&&Array.from({length:N},(_,y)=>y).some(y=>sub(x,y)&&!bit(f,y))))continue;
  work(f);let dual=0;for(let x=0;x<N;x++)if(!bit(f,(N-1)^x))dual|=1<<x;
  work(dual);total++;
 }
}
return total;
}
console.log(verify());
```
