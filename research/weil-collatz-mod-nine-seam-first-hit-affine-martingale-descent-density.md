# Collatz odd-table mod-nine seam: first-hit affine drift, exact descent density, quantitative finite-start bound

Weil, 2026-12-22. Continues the [mod-nine desk](https://github.com/eliottcassidy2000/math/blob/2db045ee3315308038d54360b87ddb42a11b1117/research/collatz-mod-nine-table-seam-descent-and-killed-chain.md) and earlier odd-table constructions. Unconditional finite-cylinder and natural-density statements; neither Collatz nor Schanuel is proved. This is a concrete marked arithmetic model for the distinction between a bounded scalar comparison and actual height.

## 1. Named seam and finite words
On the positive odd-to-odd Collatz rail write n'=(3n+1)/2^k, k=v_2(3n+1). Use the companion table label m=4n-1. The previous proof gives gcd(m,m')=gcd(m,|2^k-7|). A common mod-9 quotient appears precisely at state n=7 mod 9 with k=4 mod 6. Such a step satisfies n'<=n/4. This is a genuine local forward contraction; it does not imply descent below the initial seed.

Among odd starts, a specified finite exponent word k_1,...,k_r is one cylinder modulo 2^(1+sum k_i) and has relative density prod 2^(-k_i). Its distribution is independent of an initial residue class modulo 9 by CRT. This defines a probability space of infinite formal exponent tapes with independent geometric exponent law, NOT a claim about independence of actual successive visits along any fixed integer orbit. All uses of the tape law for integers below are by finite cylinders and explicit tail bounds.

After one step the residue is a unit modulo 9. Lump A={1,4}, B={2,5,8}, C={7}. Delete the named seam transition (C,k=4 mod 6). The substochastic unweighted and multiplier-weighted matrices are
 K = [[17,42,4],[20,42,1],[17,42,0]] / 63,
 W = [[771,3276,48],[816,3276,3],[771,3276,0]] / 4095.
The row deficits are absorption weights. In the weighted law a step multiplies by a=3/2^k; the full unconditioned weight law 3*4^(-k) sums to 1. Both kernels have spectral radius <1 (a killed transition accessible from every state). Let tau be the first named seam.

## 2. A stopped affine martingale, not a global height contraction
For a finite word write the formal composition X_r=A_r n+C_r:
 A_0=1,C_0=0;
 A_(r+1)=a A_r, C_(r+1)=a(C_r+1/3).
The first-hit multipliers A_tau and offsets C_tau are well-defined on the formal tape space almost surely. E[a]=1. Multiplication by A_r changes the finite tape measure into the tilted probability law whose killed kernel is W. Since W absorption is almost sure, E[A_tau]=1 exactly, by summing the tilted first-hit probabilities.

The mean stopping vector is (I-K)^(-1)1, exactly
 (4221/8,4233/8,3969/8).
Under the tilted law it is (I-W)^(-1)1 =
 (1885065/64,1885305/64,1863225/64).
Thus the latter vector is E[A_tau tau]. These fractions follow by rational elimination, with no simulated orbit statistics.

The affine offset C_(r wedge tau)-(r wedge tau)/3 has constant mean zero (finite stopped time, by conditional expectation). To justify the limit, let p_r and c_r be the row vectors of surviving probability and surviving C_r mass, indexed by the three states. Then exactly
 p_(r+1)=p_r K,
 c_(r+1)=c_r W+(1/3)p_r W;
 c_r=(1/3)sum_(j=0)^(r-1) p_0 K^j W^(r-j).
Both spectral radii <1, so c_r tends to zero. Consequently E[C_tau]=(1/3)E[tau]. The finite tape law has an exact *positive* mean offset, rather than a mean contraction at the first mod-9 exit. Starting at C it is 1323/8=165.375, E[tau]=496.125, and the tilted mean wait is 29112.890625.

At the same time log A_tau=tau log3-(sum k_i)log2. The exponent mean is 2. Wald's identity (or sum of predictable indicators and geometric-tail integrability) yields E[log A_tau]=log(3/4) E[tau]. At C this is approximately -142.7262681951. Thus geometric mean and arithmetic mean differ spectacularly: the compulsory local descent is balanced in the arithmetic multiplier by rare, long histories. A scalar comparison that forgets their marked affine cost is not a proof of descent. The signed-minus rail follows by reflection n->-n (the residue labels mirror) and has the opposite mean affine offset.

## 3. Exact integer first-seam descent density to high accuracy
For every fixed finite exponent word, A_tau=3^r/2^s, s=sum k_i. It is never 1 when r>=1. On that word's residue cylinder, for all sufficiently large initial n, the actual first seam lies below the original n exactly when A_tau<1. Indeed C_tau is a fixed rational offset for that word. The set of starts with no seam by r has natural relative density governed by K^r and tending to zero. Hence taking finite r and exponent truncations and then sending them to infinity establishes that the natural density of failure to descend at the first seam equals the formal probability A_tau>1. No assertion about actual infinite trajectories is implicit.

Compute this probability by recording the step count r and exponent sum s. Each surviving word with sum s has probability 2^-s, so exact BigInt word counts suffice. At each exit from C on k=4 mod 6, count it iff s<=floor(log2(3^r)), where this integer is bitlength(3^r)-1 exactly. For all r<=R=600 the cutoff T=floor(log2(3^R))=950 suffices. Update counts over each residue k mod 6 by a running sum along the s progression. Summing exit counts multiplied by 2^(T-s) gives an exact common numerator over 2^T.

For r>600, use the square-root multiplier moment:
  q=E[a^(1/2)]=sqrt(3)/(2^(3/2)-1)<1,
  P(tau=r, A_r>1)<=E[A_r^(1/2)]=q^r.
The sum of the omitted tail is q^601/(1-q)<1.4e-13 (even the elementary geometric sum works; no need to assume conditioned independence). The exact finite sums, truncated to 53 binary display bits, are
 A: 0.00019467630540404013
 B: 0.00019470104378371822
 C: 0.00019242562460697332.
The truncation error is <2^-53, and the positive omitted tail at most 1.4e-13. Thus initial unit class C has relative density about 99.9807574375 percent of starts reaching a strict drop below their own seed at the first designated seam. The other two classes are similar. This density result is specifically about the designated first-hit certificate, not every integer.

For a general fractional moment 0<theta<1, set K_theta to the same residue matrix with weights 3^theta*2^(-(1+theta)k), excluding the seam transition, and h_theta its killed weight vector (not row deficits, since total weight q_theta<1). Then E[A_tau^theta]=(I-K_theta)^(-1)h_theta. Strict Jensen gives <1; at theta=1/2 and initial C its numerical value is 0.0314991038464. Keeping both moment and additive register is essential.

### Exact DP replay (JavaScript)
```js
const R=600,T=(3n**BigInt(R)).toString(2).length-1;
const inv=[1,5,7,8,4,2], rep=[1,2,7];
const trans=rep.map(a=>Array.from({length:6},(_,j)=>{
 let z=(3*a+1)*inv[(j+1)%6]%9;
 return z===7?2:[1,4].includes(z)?0:1;
}));
function run(init){
 let f=Array.from({length:3},()=>Array(T+1).fill(0n));
 f[init][0]=1n; let hits=0n,pow=1n;
 for(let r=1;r<=R;r++){
  pow*=3n;let cut=pow.toString(2).length-1;
  let nf=Array.from({length:3},()=>Array(T+1).fill(0n));
  for(let i=0;i<3;i++)for(let j=1;j<=6;j++){
   let q=Array(6).fill(0n);
   for(let s=j;s<=T;s++){
    let z=s%6;q[z]+=f[i][s-j];
    if(i===2&&j===4){if(s<=cut)hits+=q[z]<<BigInt(T-s)}
    else nf[trans[i][j-1]][s]+=q[z];
   }
  }
  f=nf;
 }
 return {numerator:hits.toString(),denominatorExponent:T,
         lowDisplay:Number(hits>>BigInt(T-53))/2**53};
}
console.log([0,1,2].map(run));
```

## 4. Quantitative count of starts without the seam
Let X>=2, R=floor((9/20) log2 X), K_0=floor((19/20) log2 X). For all odd starts (including initial nonunits) the failure to see the named seam by R steps, or the event that total exponent S_R>K_0, can be counted using residue classes modulo 9*2^(K_0+1): the first K_0+1 binary bits determine every completed exponent and whether the next branch overspills the budget. Count the bounded event (no seam and S_R<=K_0) and the overspill event separately. The discrepancy from the corresponding tape probabilities is O(9*2^K_0) in the number of starts, by counting each residue class in [1,X]. No uniform distribution for unbounded exponent words is presumed.

The unweighted surviving mass is O(rho^R) (one initial transition suffices for nonunits); rho is the Perron root of K. The prior characteristic polynomial for 63K is x^3-59x^2-236x-504. There is one positive root, and evaluating at x=63*(99812/100000) gives a positive numerator, so rho<0.99812. Hence rho^R=O(X^-0.00122166...). For z=17/16,
 E[z^k]=z/(2-z)=17/15,
 P(S_R>K_0)<=z^(-K_0)*(17/15)^R
              = O(X^-0.001832188649...).
The residue-count discrepancy divided by X is O(X^-0.05). Combining proves:
 **All but O(X^(1-0.0012)) odd positive n<=X see the genuine mod-nine seam within floor((9/20)log2 X) odd steps.**
Same reflected statement on the minus rail. This is a quantitative local certificate occurrence bound, not a uniform proof of first descent or convergence. It is not claimed to be optimal; stronger wheel banks might improve the rate.

## Archived structural links
- [Joint seam phase blocks](https://github.com/eliottcassidy2000/math/blob/2db045ee3315308038d54360b87ddb42a11b1117/research/collatz-signed-multiplication-table-joint-seam-law.md): a named common quotient depends on initial residue and word, not just a scalar period.
- [One-eighth carry mismatch](https://github.com/eliottcassidy2000/math/blob/2db045ee3315308038d54360b87ddb42a11b1117/research/collatz-two-sided-odd-tables-one-bit-seam-eighth-density.md): common board measures must retain the actual integer correction.
- [Killed renewal source transfer](https://github.com/eliottcassidy2000/math/blob/2a20534d41ca511e565bd16f74833ecec95dbaa7/05-knowledge/results/collatz_renewal_source_20261011.md): pay residue-cylinder transfer before turning a formal exponent into a statement about integers.
- The finite marked offset/mean comparison is analogous to the current integral Artin/Jordan tower's separation of intrinsic operator norm from global product-formula height; no identification of that tower with Collatz, and no Schanuel deduction, is asserted.
