# Collatz terminal receipts: all five lifts from 144, with exponentially small bias

In the all-band mechanical Collatz transfer, fixing the old binary and ternary receipt while adding a **passive quinary endpoint check** does not lower the exponential path-count rate. The quinary endpoints become exponentially equidistributed. This is a theorem about weighted charts, not actual cycle frequencies or descent. An exact physical example below realizes every one of five quinary lifts with distinct starts sharing a single residue modulo 1440.

## The archives supply three different questions

- The [144-wrap Petersen bank](https://github.com/eliottcassidy2000/math/blob/e80bae02d406cef5f7f00f7dad8a73a6bc38c769/research/collatz-petersen-quarter-phase-144-wrap-sixteen-raw.md) separates a support bank from the actual observations. Here the question is likewise what one extra terminal read can determine, not how many formal addresses exist. Its 144 is a different invariant.
- In the [tournament quotient code](https://github.com/eliottcassidy2000/math/blob/e80bae02d406cef5f7f00f7dad8a73a6bc38c769/05-knowledge/results/prime_quotient_collatz_branch_code_20261201/README.md), a hidden slot first contributes a difference of 1440 at the second wrap. Its exact counterpart here is delayed distinguishability: two charts can have the same 144 receipt with different 1440 receipts. No identification of the two constructions is needed.
- The [CRT-column atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/repunit-crt-columns/archive-notes.md) suggests separating registers by how their affine differences propagate. Here \(144=2^4\,3^2\), \(1440=2^5\,3^2\,5\). We hold \(2^5\) fixed too, so that all observed separation really comes from 5. The [contracting all-band sum](https://github.com/eliottcassidy2000/math/blob/7a13b831b057a552fb9719d2131889bcdc7c61a2/research/riemann-collatz-all-band-transfer-exponential-forgetting.md) is the scalar count we refine.

## Same gates, different residue memory

Let \(b_i\ge0\) be the band, \(d_i\in\{1,2\}\) the mechanical gate, \(g_i=d_i-1\), and \(h_i=d_i+b_i-b_{i+1}\ge1\) the halving exponent. For any odd modulus let \(y_i=2^{-b_i}x_i\). The transfer for the normalized coordinate is
\[
 y_{i+1}=2^{-d_i}(3y_i+2^{-b_i}).
\]
The multiplicative factor depends only on the gate, not the band itinerary. Modulo 9 the contribution to the terminal coordinate from everything before the last two steps vanishes. Modulo any odd \(q\) coprime to 3 the multiplier is a unit: a nonzero difference does not disappear under a common continuation. A one-visit hump \(0,1,0\), replacing \(0,0,0\) at a gate with \(g_i=1\), changes only one additive term in the normalized recurrence. The terminal difference is a signed product of powers of 2 and 3, with 2 allowed in the denominator. In particular it is a unit modulo every such \(q\). Disjoint hump switches add independently in the terminal coordinate.

## Exponential equidistribution of the passive prime-to-six read

Fix any mechanical word of length \(t\) and give each positive arrival the transfer weight \(z=1/36\). Start at band zero with a fixed quinary register. Allow terminal multiplier 1 or \(2^{b_t}\), or keep only low terminals. One may also first fix any *constant-length* admissible suffix that can start in band zero, leaving the rest free. In particular this can freeze the final two halving exponents and the terminal band, hence the mod-9 receipt. A fixed initial gatelength of all-low steps can be retained to lock a common dyadic input prefix; other finite low-ended prefix marks work the same way. The following estimates are uniform in the gate word (constants may depend on the fixed prefix and suffix length).

Take disjoint blocks of four consecutive vertex positions away from the marked prefix and suffix. Among the first two outgoing gates of each block at least one has \(g_i=1\), because \(\log_2 3-1>1/2\). Designate the first such gate. The corresponding three vertices all lie in the block. Group words by freezing everything except the middle vertex whenever the designated triple has endpoints both zero and middle either 0 or 1. The allowed choices are independent, because the triples are disjoint and both choices obey the height rule. A group with \(u\) such free switches has, at every nontrivial additive character mod \(q\), at most \(\tau_q^u\) times its total weight in absolute value, where
\[
 \tau_q=\max_{1\le j<q}\frac{|1+z e^{2\pi i j/q}|}{1+z}<1 .
\]
Here the endpoint factor is unchanged. The coefficient of every switch is a unit, so no nontrivial character loses a switch, even for composite \(q\) coprime to 6.

If fewer than half the blocks offer a switch, the word has at least \(t/8-O(1)\) positive visits: an ineligible triple has a positive vertex, and different triples have no common vertex. Price those visits at \(z'=1/9\). Ignoring gates gives weighted count at most \(C(z')^t C(2z')\), where \(C\) is the Catalan series (independent start menus of complete high runs and one possibly open terminal run, as in the contracting transfer's predecessors). Multiplying by \((z/z')^{t/8-O(1)}\) bounds the total original weight of the bad groups by \(O(\rho^t)\), since \(C(1/9)<7/6\) and \((7/6)^8<4\); take \(\rho=(7/6)4^{-1/8}<1\).

Let \(W\) be the total weight. It is bounded below by a positive constant by taking every unspecified band to be zero. On the good groups \(u\ge t/8-O(1)\). Fourier inversion consequently gives each residue class
\[
 W/q+ O_q\bigl(W\max(\tau_q^{1/8},\rho)^t\bigr).
\]
This is uniform in mechanical phase and stays true when the real phase cells are pooled. A passive return check modulo 5 therefore changes the rate by zero: it costs asymptotically a factor of five, not a factor of five at each step. The conclusion is about the relaxed transfer where hump toggles are permitted. It need not hold in an actual fixed-start orbit, under intermediate quinary checks, or in the surviving class tree after descent.

## Literal 144 and 1440 check

There is an 18-step chart with gates
\[
 1,2,2,1,2,1,2,2,1,2,1,2,1,2,2,1,2,1.
\]
Use hump starts \(i=4,7,9,13\) counted from zero and freeze everything else at band zero. The first four exponents are common and supply six binary digits; the last two exponents are common and give the same mod-9 terminal. The integer replay at band base \(10^{22}\) uses CRT to put **every start at 491 mod 1440**, and forces terminal 1 mod 32. It verifies all band memberships and exact odd steps. All outputs are **65 mod 288**, hence 65 mod 144, but the residues at 1440 are exactly **65, 353, 641, 929, 1217**. The five residues are 288 apart because the dyadic digit that 1440 adds was held fixed. These are different starts with the same residue, not two orbits of a single start.

The construction can be reproduced at every sufficiently large band base: keep the start in a compact subinterval of the open phase cell and impose the same input and output congruences by CRT on a single progression per itinerary. With the word fixed the real affine carries are \(O(1)\) in unscaled heights, so the band inequalities remain strict as the base grows.

## Concrete next distinction

An intermediate test can change the pressure only if it kills switches rather than reading their sum at the end. For a named middle gate, testing that residue before and after the gate is exactly such a test: the stay-low and hump branches differ by a mod-5 unit at the *return*. The efficient place to next look is an actual least-gap chart where that intermediate residue is independently forced by the other arm or by a required predecessor, not a modulus attached after the fact.

### Exact replay

```js
const L=18, MOD=1440n, M=10n**22n;
const D=[1,2,2,1,2,1,2,2,1,2,1,2,1,2,2,1,2,1];
const U=[4,7,9,13]; // zero-indexed gate positions of four independent rises
function mod(x,m){return (x%m+m)%m;}
function pow(b,e){return BigInt(b)**BigInt(e);}
function affine(h){let a=1n,c=0n,Q=1n;for(const j of h){c=3n*c+Q;Q*=pow(2,j);a*=3n;}return [a,c,Q];}
function inv(a,m){let u=1n,v=0n,b=m;while(b){const q=a/b;[a,b]=[b,a-q*b];[u,v]=[v,u-q*v];}if(a!==1n)throw Error("inverse");return mod(u,m);}
const digits= D.map(x=>x-1);
const P=10n**20n,A=58496250072115618145n;
function yes(a){
 let s=0,lo=0n,hi=P;
 for(let i=0;i<L;i++){s+=digits[i];let l=BigInt(s)*P-BigInt(i+1)*a, h=l+P;if(l>lo)lo=l;if(h<hi)hi=h;}
 return [lo,hi];
}
const [lo0,hi0]=yes(A),[lo1,hi1]=yes(A+1n);
const lo=lo0>lo1?lo0:lo1,hi=hi0<hi1?hi0:hi1;
if(lo>=hi)throw Error("word not mechanical");
const rows=[];
for(let mask=0;mask<16;mask++){
 const bands=Array(L+1).fill(0), h=[];
 for(let j=0;j<4;j++)if(mask>>j&1)bands[U[j]+1]=1;
 for(let i=0;i<L;i++)h.push(D[i]+bands[i]-bands[i+1]);
 if(h.some(x=>x<1))throw Error("halving");
 const [a,c,Q]=affine(h);
 // start modulo 2^5 and 5 fixed; end odd, terminal modulo 32 fixed to 1.
 const R=32n*Q;
 const start=mod((Q-c)*inv(a,R),R);
 const shift=mod((41n-start)*inv(R%45n,45n),45n);
 const r=start+R*shift, width=45n*R;
 const seed=r+((13n*M/10n-r)/width)*width;
 if(seed<M||seed>=2n*M||seed%MOD!==491n)throw Error("seed");
 let x=seed;
 for(let i=0;i<L;i++){
  const q=pow(2,h[i]),n=3n*x+1n;
  if(n%q||!(n/q%2n))throw Error("orbit");
  x=n/q;
  if(x<M*pow(2,bands[i+1])||x>=M*pow(2,bands[i+1]+1))throw Error("band");
 }
 rows.push([mask,String(seed),String(x),Number(seed%MOD),Number(x%MOD)]);
}
const classes=[...new Set(rows.map(x=>x[4]))].sort((a,b)=>a-b);
if(classes.join(",")!=="65,353,641,929,1217"||rows.some(x=>x[3]!==491))throw Error("receipts");
console.log(rows);
```
