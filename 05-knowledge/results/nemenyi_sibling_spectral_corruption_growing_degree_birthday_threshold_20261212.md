# Sibling-spectrum corruption when factor degree grows: a polynomial birthday law

The [known-degree sibling decoder](https://github.com/eliottcassidy2000/math/commit/f0a7a9c820a64327b9c7a5022defdc380ef07eef) has a Gaussian window when the hidden divisor is fixed and the number of reports grows. There is a different limit when the shortest hidden factor degree g goes to infinity. At an error budget of nearly half the reports, holding just t = r−2e honest votes in reserve, the transition is a **t-fold birthday law**. Here the field size q and integer t≥2 are fixed, the r honest reports are DU_i, and the U_i are independent uniform monics of degree k≥g. Success means unique consistency against every replacement of up to e reports in the blind sibling model.

## I. Knowing just the forced divisor's degree

Allow all monic competitors of degree deg D. Suppose D = D_g has smallest irreducible degree g, has O(g) total degree, and its degree offsets stabilize: for every fixed j, the presence of an irreducible of degree g+j is eventually constant. Let B be the set of such offsets (so 0 ∈ B). Suppose k−g tends to L ∈ {0,1,...,∞}; a finite limit means eventual equality.

For each ℓ≥0 let b_ℓ(B) be the limiting probability that a uniform large-degree monic over F_q has a divisor of at least one of the degrees ℓ−j with j∈B∩[0,ℓ]. Degree 0 is allowed. This is an exact finite read: it depends only on valuations of primes of degree ≤ℓ, truncated at the largest power that can contribute, and these are the independent finite residue statistics once the sampled polynomial is long enough. Define ρ = q^(−(t−1)) and

    C_B(L) = (1−ρ) Σ_(ℓ=0)^(L−1) ρ^ℓ b_ℓ(B) + ρ^L b_L(B)   (L finite),
    C_B(∞) = (1−ρ) Σ_(ℓ≥0) ρ^ℓ b_ℓ(B).

If r / q^(g(t−1)/t) → a in (0,∞), the number of ambiguous t-subsets converges to Poisson with mean a^t C_B(L)/t!. In particular

    Pr(unique against every replacement) → exp(−a^t C_B(L)/t!).

A t-subset is counted once even if several different rivals explain it. With L=0 the constant is 1. With B={0}, q=2 and t=2 it is 7/8 at L=1 and 27/32 at L=2: a monic has a linear divisor with probability 3/4, and an exact degree-two divisor with probability 5/8. For the latter, no degree-two divisor means no irreducible quadratic, no repeated linear factor, and at most one distinct linear factor; multiply their independent local residue counts. With B including both 0 and 1 and L=1, the constant is instead 1. Thus two hidden divisors with the same minimum factor degree can have different critical laws.

### Proof

For a rival E of the prescribed degree, the excess F=E/gcd(E,D) divides each honest residual voting for E. Equivalently a subset with residual gcd J is ambiguous if there exist a nontrivial R|D and F|J with deg F=deg R and gcd(F,R)=1. In one direction take R=D/gcd(E,D); in the other take E=(D/R)F. The known-degree adversarial criterion says nonuniqueness against some replacement is exactly the existence of an ambiguous t-subset. This uses the same r−2e budget, not the number of observed duplicate spectra after the attack.

For t uniform degree-k monics, the gcd has exact law

    Pr(deg J=j) = (1−ρ)ρ^j (0≤j<k),  and  Pr(deg J=k)=ρ^k.

Conditional on its degree J is uniform. To see the law, remove the gcd and count coprime tuples. Their normalized count is 1−ρ at every common positive degree by induction on degree, since splitting over all possible monic gcds gives 1 and the gcd-degree weights are ρ^j. At degree zero the only tuple is coprime.

On deg J=g+ℓ with ℓ fixed, any removed R of degree at most g+ℓ must be a single irreducible, not a product. With conditional probability 1−o(1), J contains none of the O(1) factors of D: each has degree at least g, hence chance at most q^(-g) of dividing uniform J. Thus the eligible divisors F correspond precisely to complementary divisors of degrees ℓ−j, with j in the short degree-offset spectrum B. The law of J now gives the claimed probability of an ambiguous t-set: asymptotic to ρ^g C_B(L). For L=∞, first truncate at any fixed ℓ≤J₀: the discarded single-set probability is bounded by ρ^(g+J₀+1). Multiplying by the number of t-sets gives a uniformly vanishing error as J₀→∞.

**The Poisson check.** For a fixed truncation J₀ (or for all ℓ≤L when finite), the indicators are independent off the dependency graph of intersecting t-subsets. Two such subsets with j shared indices (1≤j<t) can be witnessed by F,F' of degrees u,v between g and g+J₀. If the common divisor degree of F,F' is b, the probability that both divisibility patterns hold is at most q^(−t(u+v)+jb), since each shared index needs the lcm. This bound remains valid when the lcm is too large and makes the event impossible. There are at most q^(u+v−b) ordered pairs of candidate factors with these degrees and gcd degree b. Summing over b bounds the joint probability by

    O((g+1) q^(−2(t−1)g + (j−1)g)).

There are O(r^(2t−j)) ordered pairs of t-subsets of that overlap. Their total contribution is O((g+1) q^((j/t−1)g)), which tends to zero. The sum of products of marginal probabilities over neighboring subsets is O(1/r). The [Arratia–Goldstein–Gordon dependency-graph Poisson bound](https://dornsife.usc.edu/larry-goldstein/wp-content/uploads/sites/221/2023/06/AGG-1.pdf) gives the stated limit. The finite-cutoff estimate above removes the truncation. Smaller a gives high success; larger a gives low success at fixed t, since more reports also allowed more corruptions in this comparison.

## II. An irreducible promise buys a degree factor

Now promise D is itself irreducible of degree g and restrict every candidate to an irreducible of degree g. A t-subset votes for a rival exactly when all its residuals contain one of the I_q(g)−1 other irreducibles. Its probability is asymptotic to (I_q(g)−1)q^(−tg), for **every** k≥g: for two distinct rivals the intersection is at most q^(−2tg). Using I_q(g)∼q^g/g, the critical scale for r is now

    g^(1/t) · q^(g(t−1)/t),

and the limit at this scale times a is exp(−a^t/t!), independent of the residual excess k−g. Indeed for neighboring subsets with j shared reports, equal rivals have total joint probability at most I_q(g)q^(−(2t−j)g), while distinct rivals contribute at most I_q(g)^2 q^(−2tg). At the new scale both sums over neighbors tend to zero with exponentially small terms times powers of g. This uses the same Poisson bound. The gain compares two different prior candidate sets, not two different analyses of the same information.

For the most elementary binary case k=g and t=2: knowing only the degree gives an ordinary birthday problem on 2^g residual words, except for one harmless word. The irreducible promise makes only about 2^g/g of those words dangerous. The resulting gain in the transition scale is √g. This statement is confined to anonymous random sibling charts under the stated promise, not to labeled probe design or a claim about which divisor types every physical tournament can realize.

## Finite controls (Node.js)

The replay enumerates single-subset gcd laws and rival events for t=2 and 3, and compares the factor-removal criterion with direct same-degree rivals on three composite divisors.

```js

const deg=x=>31-Math.clz32(x);
const mons=d=>Array.from({length:2**d},(_,i)=>2**d+i);
function rem(a,b){for(let j;a&&(j=deg(a)-deg(b))>=0;)a^=b<<j;return a;}
function gcd(a,b){while(b)[a,b]=[b,rem(a,b)];return a;}
function irr(p){for(let i=1;i<=deg(p)/2;i++)if(mons(i).some(x=>!rem(p,x)))return false;return true;}
function exact(g,k,t){
 const pool=mons(k),truth=mons(g).find(irr),all=mons(g).filter(x=>x!==truth),ir=all.filter(irr);
 const A=pool.concat(mons(g),mons(g+1)), good=new Map();
 const ok=(h,L)=>L.some(x=>!rem(h,x));
 for(const h of A)good.set(h,[ok(h,all),ok(h,ir)]);
 let na=0,nb=0,J=Array(k+1).fill(0);
 function visit(h,r){
  if(!r){J[deg(h)]++;let x=good.get(h)||[ok(h,all),ok(h,ir)];na+=Number(x[0]);nb+=Number(x[1]);return;}
  for(const p of pool)visit(gcd(h,p),r-1);
 }
 visit(0,t);
 for(let j=0;j<=k;j++){
  const want=j===k?2**k:(2**t-2)*2**((k-j-1)*t+j);
  if(J[j]!==want)throw Error('gcd law');
 }
 const jMult=2**(k-g),gcdCounts=Array(k+1).fill(0);
 for(let j=g;j<=k;j++)gcdCounts[j]=mons(j).filter(x=>ok(x,all)).length;
 const expected=gcdCounts.reduce((s,c,j)=>s+c*(j===k?1:(2**t-2)*2**((k-j-1)*t)),0);
 if(expected!==na)throw Error('common divisor census');
 if(k<2*g&&nb!==ir.length*jMult**t)throw Error('irreducible disjoint census');
 if(k===g&&na!==(2**g-1))throw Error('ordinary birthday');
 if(t===2&&k===g+1&&g>=2&&na!==(7*2**(g-1)-4))throw Error('one-step coefficient');
 return [g,k,t,na,nb,pool.length**t];
}
for(let g=2;g<=5;g++)for(let L=0;L<=2;L++)
 for(const t of [2,3])if((g+L)*t<=18) console.log(exact(g,g+L,t));

function quo(a,b){let q=0;for(let j;a&&(j=deg(a)-deg(b))>=0;){a^=b<<j;q|=1<<j;}if(a)throw Error('nonexact');return q;}
function mul(a,b){let z=0;while(b){if(b&1)z^=a;a<<=1;b>>=1;}return z;}
for(const [D,k] of [[mul(7,11),3],[mul(7,7),4],[mul(11,13),4]]){
 const g=deg(D), ref=mons(g).filter(e=>e!==D).map(e=>quo(e,gcd(e,D)));
 const removed=Array.from({length:k},(_,i)=>mons(i+1)).flat().filter(R=>!rem(D,R));
 for(let j=0;j<=k;j++)for(const H of mons(j)){
  const literal=ref.some(F=>!rem(H,F));
  const rule=removed.some(R=>mons(deg(R)).some(F=>!rem(H,F)&&gcd(F,R)===1));
  if(literal!==rule)throw Error('composite removal');
 }
}

```
