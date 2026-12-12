# Knowing the divisor's degree changes the adversarial sibling threshold

[Gauss's sibling law](https://github.com/eliottcassidy2000/math/commit/76c360cb39b0a7de6c7bfac801e8c6ffeba2829e) gives independent spectra D U_i over a fixed hidden core. [Ramanujan's blind factor-vote decoder](https://github.com/eliottcassidy2000/math/commit/e2ba36122c2d7af258dd04b2cc62f3d40e8f1de0) has a binary threshold of one quarter when it does not enforce the degree of the unknown D. A decoder that is given only that degree can do better. Its threshold depends on the *smallest irreducible degree in D*, not on the alphabet alone.

## Exact worst-case certificate

Fix a field F_q and a nonconstant monic D of known degree s. Let r honest reports be D U_i, where the U_i are independent uniform monic polynomials of fixed degree k. An adversary may replace up to e<r/2 reports by any monic polynomials of the original report degree. The decoder keeps every monic candidate E of degree s dividing at least r−e reports; the true D is always on that list. This is the abstract blind polynomial model; it does not assume access to the underlying tournament, individual probe identities, or the set of divisors realizable by additional graph constraints.

Define F_E=E/gcd(E,D). Unique consistency under **every** allowed replacement is equivalent to

    #{i : F_E divides U_i} < r−2e   for every E≠D of degree s.

Indeed E divides an honest report exactly when F_E divides U_i. Replacing e entries can add at most e votes. Conversely, if E starts with at least r−2e votes, at most e nonvoting reports need to be replaced by multiples of E to bring it up to r−e. Such monic replacements exist of the specified report degree. The resulting transcript is also within e replacements of an honestly generated list for E by replacing its remaining nonmultiples, so it cannot certify uniqueness in the stated model.

## Sharp threshold and the critical window

Let g be the smallest degree of an irreducible factor of D. Every alternative E of the same degree removes and inserts equal degree: deg F_E=deg(D/gcd(E,D))≥g. This lower bound is attained: remove one copy of a minimum-degree factor f and replace it by any other monic T of degree g. The collection S of distinct minimum-degree excess polynomials is precisely all monics of degree g, except that when D has only one distinct factor of degree g that factor itself must be left out. Indeed equality in the degree bound means the removed polynomial is one such f and the inserted polynomial of degree g is coprime to f.

If k<g then no honest report votes for any wrong candidate; every e<r/2 is uniquely decoded. If k≥g, a degree-g excess receives a vote with probability p=q^(−g), and every excess of larger degree has strictly smaller probability. Since the candidate set is finite for fixed D and q, the law of large numbers gives a sharp corruption fraction

    β* = (1−q^(−g))/2.

The probability of unique consistency against every replacement tends to one below β* and to zero above it. For binary D with no factor of degree below three, this is at least 7/16, rather than 1/4. Knowledge of the degree removes some of the blind decoder's spurious candidates but is not a result about other side information.

There is an exact limit in the O(√r) window. If r−2e=rp+u√r+o(√r), the limit is Pr(Z_T<u for all T∈S), where Z is a centered Gaussian with covariance

    Cov(Z_T,Z_V) = 1_{deg lcm(T,V)≤k} q^(−deg lcm(T,V)) − p².

Take the joint central limit theorem of the minimum-degree divisibility indicators; each larger-degree excess is negligible by its strictly lower mean. Each coordinate variance is p(1−p)>0, so the boundary has probability zero even when the covariance matrix is singular. Over F₂ with g=1 and k≥2 the exact-threshold probability (u=0) is 1/2 if D has just one distinct linear factor, 1/4 if it has both. With k=1 and both linear factors, the two counts sum to r on every transcript before replacement, yielding zero success at u=0.

A separate useful model is a prior promise that D is irreducible of degree s and competitors must be irreducible too. Then S is the other irreducibles of degree s. For k≥2s those pairwise indicators have zero covariance (distinct irreducibles are coprime). The limiting Gaussian is independent, and the window is Φ(u/√(p(1−p)))^(I_q(s)−1), with I_q(s) the monic irreducible count. If I_q(s)=1, there is no rival and success is automatic at every corruption level.

## Exhaustive replay

The replay checks 125,328 binary adversarial transcripts across 1,032 honest lists. It includes both one and two distinct linear factors and a degree-three case. It compares literal uniqueness after every zero- or one-position replacement with the exact excess-count condition. This is a decoder result for the tournament-derived sibling model, not a Gilbreath or absolute shtuka result.

```js
const deg=x=>31-Math.clz32(x);
function mul(a,b){let c=0;for(;b;b>>=1,a<<=1)if(b&1)c^=a;return c;}
function div(a,b){let c=0;for(let d; a&&(d=deg(a)-deg(b))>=0;a^=b<<d)c^=1<<d;return [c,a];}
const divides=(a,b)=>div(b,a)[1]===0;
const gcd=(a,b)=>b?gcd(b,div(a,b)[1]):a;
const mons=d=>Array.from({length:1<<d},(_,i)=>(1<<d)+i);
let checks=0,instances=0;
for(const [D,k,r] of [[2,2,4],[6,2,4],[11,3,3],[9,1,3]]){
 const cand=mons(deg(D)).filter(x=>x!==D),poss=mons(deg(D)+k),a=Array(r);
 function visit(i){
  if(i<r){for(const u of mons(k)){a[i]=u;visit(i+1);}return;}
  const honest=a.map(x=>mul(D,x));instances++;
  const max=Math.max(...cand.map(E=>{const F=div(E,gcd(E,D))[0];return a.filter(x=>divides(F,x)).length;}));
  for(const e of [0,1]){
   let ambiguous=false;
   const read=b=>{checks++;if(cand.some(x=>b.filter(y=>divides(x,y)).length>=r-e))ambiguous=true;};
   read(honest);
   if(e)for(let j=0;j<r;j++)for(const v of poss){const b=honest.slice();b[j]=v;read(b);}
   if(ambiguous!==(max>=r-2*e))throw Error([D,k,r,e,a,max]);
  }
 }
 visit(0);
}
console.log({instances,checks});
```
