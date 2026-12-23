# p-color affine shell geometry: exact primitive-prime cutoff and directional exits

Extends [the forced-floor two-rail shell census](https://github.com/eliottcassidy2000/math/commit/1c041b33fda8df6a7ac97d0392caf7ace0783e8c), [Euler's one-shell theorem](https://github.com/eliottcassidy2000/math/commit/60a8c0fb4442bec0c048aa7cdc0eb58416b4a177), and [Euler's directional exit law](https://github.com/eliottcassidy2000/math/commit/ade4c91259fb845b04f56dae3769a25f502eb997).

Let p be prime, a≥2 coprime to p, b≥1 coprime to p. Work on positive p-units sufficiently large that a x−b>0, using the signed maps
    T_s(x)=(a x+s b)/p^v_p(a x+s b), s=±1.
We consider strict survival above the original seed within one absolute p-shell [B,pB), B=p^H. This is a p-color abstract superclass of the signed Collatz shell (a,p,b)=(3,2,1), not an assumed global convergence theorem.

Put alpha=log_p a, S_i=floor(i alpha), lambda_i=a^i/p^S_i in (1,p), and m=ceil(1/alpha). Let ell be the cycle length of zero under the permutation f_s(x)=a x+s b mod p. The length is independent of the chosen sign. Explicitly ell=ord_p(a) if a≠1 mod p, and ell=p otherwise.

## 1. Exact cutoff: arbitrary high-shell dwell exists if and only if ell>m

The homogeneous floor itinerary is forced for any fixed depth N in all sufficiently high shells. Proof is identical to the binary shell comparison: for an actual cumulative valuation V_i,
    x_i/x=(a^i/p^V_i) ∏_(j<i)(1+s b/(a x_j)).
On a strict surviving trajectory every x_j≥B. The product is squeezed between 1−Nb/(aB) and exp(Nb/(aB)). The two positive phase margins of lambda_i from 1 and p exclude V_i≤S_i−1 and V_i≥S_i+1 once B is large enough. Necessarily V_i=S_i at every prefix. The homogeneous ratio lies strictly between 1 and p by coprimality.

The FLOOR ITINERARY itself is physically feasible precisely when every completed run of zero valuations followed by a positive valuation has length z≤ell−2. Indeed throughout a zero-valuation run, endpoint residues advance by f_s. Immediately before a positive valuation the next raw affine value must be zero mod p. Going backward through z zero valuations gives the successive residues f_s^(−1)(0),...,f_s^(−z−1)(0). All are nonzero iff z+1<ell. This is the entire local obstruction: after a positive division, choose the next endpoint unit residue by one more p-adic digit.

For an explicit simultaneous proof, given the nonnegative valuation word with cumulative S_i, define C_0=0, C_i=a C_(i−1)+b p^S_(i−1). The final congruence
    a^N x+s C_N≡p^S_N t mod p^(S_N+1)
has one initial residue for every fixed terminal unit t. Since later terms are divisible by p^S_i, every intermediate affine numerator is divisible by p^S_i. The preceding backward permutation test supplies the nonzero residues on all completed zero runs. These nonzero endpoint residues make every prescribed valuation exact. The trailing zero run of length z excludes exactly the z+1 residues 0,f_s^(-1)(0),...,f_s^(-z)(0) at its beginning if z<ell. Equivalently it admits p−1−z terminal unit residues. All such choices are compatible with one initial residue modulo p^S_N (and differ only in the last p-adic digit).

If alpha≥1 every step is positive and m=1; ell≥2 automatically. If alpha<1 the positive steps in the floor schedule occur at i_j=ceil(j/alpha). Their gaps are at most m, with the first gap exactly m. Thus the maximum completed zero run has length m−1. A legal floor itinerary exists for every N iff ell>m. When it does, the affine corrections are bounded by bN/a in the normalized endpoint (C_i/a^i), so every legal cylinder admits strict same-shell survivors at arbitrarily high common shell heights on both signs. When ell≤m, the first positive stage at step m is impossible; no strict m-step survivor exists in a sufficiently high p-shell. This is a finite, uniform-in-height first obstruction, not an assertion about all small seeds.

## 2. The cutoff is a prime divisor geometry, not a random exception

For a<p, ord_p(a)≥m because p divides a^ell−1 and a^ell>p. Thus the only failing case is exact equality ell=m, equivalently
    a^(m−1)<p<a^m and p | (a^m−1).
In this case p is necessarily a primitive divisor at exponent m. The cofactor k=(a^m−1)/p is a positive integer STRICTLY less than a. So this is exactly the primitive divisor on the large end of the first possible exponent rung. Conversely such a prime divisor must have order m by the same size fence. If p<a the cutoff always passes.

Two striking exact specializations:
- a=2, p odd: failure iff p=2^m−1 is a Mersenne prime. Cofactor<2 forces 1.
- a=3, p>3: failure iff p=(3^m−1)/2 is a ternary repunit prime. Cofactor<3 and evenness force 2.
The primality conditions here are genuine equivalences, not assertions about how many such primes exist. In particular the first a=3 cutoff is p=13, at depth3; 1093 is another such prime (m=7). This gives a natural numerical-geometric role to Zsigmondy primitive rungs and the 3→5 p-option transition without making an unsupported analogy with Fermat primality.

Exact enumeration for a=2..9 and primes p≤200 coprime to a (359 cases), checking every possible initial residue modulo p^(S_m+1) for the first m floor letters, matched the dichotomy: p−1 legal residues if ell>m, zero otherwise. Failing pairs (p,m) were
    a=2: (3,2),(7,3),(31,5),(127,7);
    a=3: (13,3);
    a=4: (5,2);
    a=5: (31,3);
    a=6: (7,2),(43,3);
    a=8: (73,3);
    a=7,9: none in this range.
Growth of the actual small-integer orbits is not being claimed.

## 3. Full high-shell census

For a feasible depth N let z_N be the number of trailing zero valuations, h_N=p−1−z_N (with the preceding assumption z_N<ell). The feasible initial residues are h_N classes modulo M=p^(S_N+1). On each such class the upper-shell condition cuts one common interval at
    U_s(B)=min_i (pB/lambda_i−s C_i/a^i).
For high enough B the lower condition is automatic on the floor word. Write L_N=p/max_{i≤N}lambda_i, and L_0=p. As B→∞ through absolute shell heights, the proportion of p-unit shell seeds that survive N steps tends exactly to
    h_N/(p−1)^2 · p^(−S_N) · (L_N−1).
The p=2 expression is the binary theorem. Matveev's bound for fixed a,p gives the asymptotic exponent −log a on the feasible infinite-floor branch, and a common lift height S_N+O(log N) p-adic digits for paired plus/minus seeds. Each complementary residue pair has an exact endpoint sum lambda_i(x+y).

## 4. Euler's directional exit law for every p-color

At depth i in a nonempty high-shell survivor family, let h=p−1−z_i, and I=1 if the residue just before a positive valuation, −s b/a mod p, is among the h possible current endpoint residues. The trailing-zero test gives I=1 iff z_i+1<ell. Each residue class occurs with equal limiting frequency in the same truncated physical shell interval. On the special residue the next valuation j≥1 occurs with conditional probability (p−1)/p^j: varying the initial lift parameter changes the current endpoint by a unit times p, and the exact next p-adic digit is uniformly counted in the limit. On all other residues j=0.

Let k=S_(i+1)−S_i and G=(L_(i+1)−1)/(L_i−1), the common shell-interval fraction. If k≥1, the exact limiting next-step probabilities among depth-i survivors are
    down = (I/h) p^(−k),
    stay = (I/h)(p−1)p^(−k) G,
    top  = 1−down−stay.
If k=0:
    down = I/h,
    stay = (1−I/h) G,
    top  = 1−down−stay.
Indeed valuations above k give homogeneous ratio below1, below k above p, and the one floor valuation is cut by the next rotation record. Offset ambiguities vanish in the limit at fixed depth by the nonzero phase margins. These are not independent probabilistic steps; they are conditional counts of actual progressions.

At a failing primitive rung ell=m, the first positive floor letter has I=0. Every depth-(m−1) high-shell survivor (if nonempty) exits through the TOP at that step. No down mass is created. For binary a=3,p=2, I=h=1 and k=1 or2, giving Euler's half/quarter directional formulas exactly. This also exposes why ignoring the p-unit residue clock would predict an erroneous geometric survival probability at the primitive cutoff.

## 5. Replay of first-rung classification

```js
let primes=[];for(let p=2;p<=200;p++){let ok=true;for(let d=2;d*d<=p;d++)if(p%d===0){ok=false;break}if(ok)primes.push(p)}
let cases=0;
for(let a=2;a<=9;a++)for(let p of primes){
 if(a%p===0)continue;
 let m=1,pow=a;while(pow<p){pow*=a;m++}
 let ell=1,z=a%p;if(z===1)ell=p;else while(z!==1){z=z*a%p;ell++}
 let S=0,P=1,as=[];
 for(let i=0;i<m;i++){P*=a;let s=0,Q=1;while(Q*p<=P){Q*=p;s++}as.push(s-S);S=s}
 let M=p**(S+1),c=0;
 for(let r=1;r<M;r++){if(r%p===0)continue;let x=r,ok=true;
  for(let i=0;i<m;i++){x=a*x+1;let v=0;while(x%p===0){x/=p;v++}
   if(v!==as[i]){ok=false;break}}
  if(ok)c++}
 if(c!==(ell>m?p-1:0))throw Error("cutoff");
 cases++;
}
if(cases!==359)throw Error("count");
```

Archive bridges: [common physical phase witnesses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/phase-window-common-physical-witness.md), [prior first shell primitive inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/first-shell-prime-isolation/README.md), and [the dual odd-table Ferrers carry board](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/collatz-odd-table-dual-carry-join-transducer.md). The p-permutation orbit is the additional finite tag needed to distinguish an admissible floor itinerary from one that is only real-geometrically plausible.