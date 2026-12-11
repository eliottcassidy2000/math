# All polynomial terms in the rare fixed-denominator height law

The [rare higher-denominator law](kaczynski_polarized_critical_exact_rare_higher_denominator_20261211.md) gives the largest support contribution at denominator q=p^j, j≥2. The [residue histogram method at the first digit](riemann_conditioned_odd_prime_short_span_three_and_histogram_census_20261211.md) extends to primitive cyclic classes mod q, not just finite-field projective lines. It gives every polynomial term on the exponential scale q^(−R), and the rare event that the *new denominator directions themselves* span at least two real dimensions.

Fix p,j and let horizontal rank R→∞, with any truncation depth a≥j. Only vectors of exact denominator at least q are counted below, and the scaled radius is strictly less than one. Put M=q²−1.

## Why the whole polynomial survives

At exact denominator q the event for a numerator w primitive mod p is S w=0 mod p^j, of probability q^(−R). It depends exactly on its primitive cyclic class, i.e. its unit-multiple orbit mod q. For any two distinct classes choose a basis taking w to e_1. The other has a complementary component of valuation s<j, hence, after a second basis change fixing e_1, it has the form u e_1+p^s e_2 modulo p^j. Congruence preserves the Haar symmetric distribution. After imposing the full first column, the second condition costs (j−s)(R−1) more digits. The joint probability is at most q^(−R)p^(−R+1), not merely a bound restricted to sign vectors. There are polynomially many candidates at this fixed q. Thus, up to o(q^(−R)), exactly one eligible cyclic class contributes, and its probability weight is q^(−R). By the cited higher-denominator estimate the entire tail beyond q costs o(q^(−R)) too, uniformly in all a≥j.

To count the classes, let n_i be the histogram of centered magnitudes i=1,…,floor(q/2), with a nonzero count at some i prime to p. Enumerate those with Σi² n_i≤q²−1, and put m=Σ n_i. For each unit u mod q use the row of signed centered residues w_(u,i) of ui (on a tie use +q/2). Call u active if Σ n_i w_(u,i)²<q², and let L be the number active. Each class occurs exactly L times in the list of its active centered representatives, since the unit action on primitive vectors is free. Its contribution from the histogram is
```
[∏_i ε_i^(n_i)] · [m! / ∏_i n_i!] · binom(R,m) / L,
ε_i = 1 if 2i=q, 2 otherwise.
```
This counts every coefficient of the polynomial. For span dimension, mark each coordinate type that can individually switch its lift for at least one active unit, using added square cost q²−2q|w_(u,i)|. Then the span equals the number of marked coordinates plus the rational rank of the active rows projected on the present unmarked types, exactly as at the first digit. This also handles dyadic ties (a zero-cost switch in a coordinate).

The first four support degrees for any hit are M,M−1,M−2,M−3. The first three have coefficient 2^(m−1) at degree m. At m=M−3 one entry of magnitude two becomes affordable, giving coefficient (m+1)2^(m−1) unless q=4. There that residue equals its negative, and the coefficient is (m+2)2^(m−2). In these degrees there cannot be two active units up to sign: two rows for non-opposite units have total square cost at least five per supported coordinate. Thus the dyadic correction is a literal counting change, not an analytic error term.

## The leading two-direction law at a late digit

Set h=floor(q/2) and m_2=2qh−h² (so m_2=3q²/4 when q is even). The probability of at least two independent real directions among vectors of denominator ≥q is asymptotic to
```
q^(−R) · binom(R,m_2) · m_2 · 2^(m_2−1)    if q is odd,
q^(−R) · binom(R,m_2) · m_2 · 2^(m_2−2)    if q is even.
```
Two non-opposite active units cannot achieve this support, because it exceeds 2(q²−1)/5. In a single centered multiplier up to sign, one affordable switch at magnitude u requires m−1+u²+q²−2qu≤q²−1, hence m≤2qu−u²≤m_2. Equality forces u=h and all other nonzero coordinates to be units of magnitude one. The switched coordinate is unique, and adding its coordinate line to the center gives real dimension exactly two. Choose that slot, its support, and its signs; the sign of the special slot counts only once in the even case. This is a dyadic switch in the real marks even at fixed later denominator. The argument does not assert that shorter denominators are absent on this rarer event.

## Replay

Exact histogram coefficients and the leading two-direction support for q=4,8,9. At q=4 the coefficient at support 12 for any hit is 14,336, of which 12,288 gives two real directions.

```js
console.log((function(){
function census(p,q){
 const h=Math.floor(q/2),N=Array(h).fill(0),units=Array.from({length:q-1},(_,i)=>i+1).filter(x=>x%p),F=[1n];
 for(let i=1;i<q*q;i++)F.push(BigInt(i)*F[i-1]);
 const den=F[units.length],top={},span={};let hi=0,best=0n;
 const rows=units.map(u=>N.map((_,i)=>{const x=u*(i+1)%q;return x>h?x-q:x;}));
 function add(m){
   if(!N.some((n,i)=>n&&(i+1)%p))return;
   const active=[],copy=Array(h).fill(false);
   for(const z of rows){const cost=z.reduce((s,x,i)=>s+N[i]*x*x,0);
     if(cost>=q*q)continue;active.push(z);
     for(let i=0;i<h;i++)if(N[i]&&cost+q*q-2*q*Math.abs(z[i])<q*q)copy[i]=true;
   }
   let v=(1n<<BigInt(m-(q%2?0:N[h-1])))*F[m]*(den/BigInt(active.length));
   for(const n of N)v/=F[n];
   if(m>=q*q-4)top[m]=(top[m]??0n)+v;
   let k=0;const M=active.map(z=>z.filter((_,j)=>N[j]&&!copy[j]).map(BigInt));
   for(let j=0;j<M[0].length;j++){
     const u=M.findIndex((z,i)=>i>=k&&z[j]);
     if(u<0)continue;[M[k],M[u]]=[M[u],M[k]];
     for(let v=k+1;v<M.length;v++)if(M[v][j]){
       const a=M[k][j],b=M[v][j];M[v]=M[v].map((x,i)=>a*x-b*M[k][i]);
     }
     k++;
   }
   k+=N.reduce((s,n,i)=>s+(copy[i]?n:0),0);
   if(k>=2){if(m>hi){hi=m;best=0n;}if(m===hi)best+=v;}
 }
 function run(j,budget,m){
   if(j===h){add(m);return;}
   const z=(j+1)**2;
   for(let d=0;z*d<=budget;d++){N[j]=d;run(j+1,budget-z*d,m+d);}
 }
 run(0,q*q-1,0);
 const re=x=>{if(x%den)throw Error("nonintegral");return String(x/den);};
 return {p,q,top:Object.fromEntries(Object.entries(top).map(([k,v])=>[k,re(v)])),spanTwo:[hi,re(best)]};
}
return [[2,4],[2,8],[3,9]].map(([p,q])=>census(p,q));
})());
```
