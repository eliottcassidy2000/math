# Signed Collatz parity: growth-repetition lower bounds and morphic obstructions

2026-12-22. Extends Hardy's square-prefix obstruction to arbitrary repeated factors of one marked positive integer orbit, and [the previous fork factor-complexity result](https://github.com/eliottcassidy2000/math/blob/0364656193825d6e2c0467ac26679cf55bf879c0/05-knowledge/results/collatz_fork_factor_complexity_20261211.md) to the full signed shortcut map (source link corrected in archive references below). No proof of unrestricted Collatz or exclusion of every cycle.

Let T_σ(n)=n/2 for even n and (3n+σ)/2 for odd n, σ=±1. Write x_j for a positive orbit and w for its parity word. Assume it is not eventually periodic, hence its actual integer heights are all distinct and x_j→∞. Write P(l) for the number of distinct length-l contiguous factors, r(l) for the shortest prefix containing a repeated length-l factor (as in [Bugeaud–Kim](https://arxiv.org/abs/1510.00279)), and λ=limsup_j (log₂ x_j)/j.

## 1. Height-repetition duality

Equal parity l-blocks at positions u<v force x_v≡x_u mod 2^l by parity-vector injectivity. Distinctness gives 2^l≤|x_v−x_u|. For every ε>0,
 max_{j≤v} log₂ x_j ≤ C_ε+(λ+ε)v.
The two occurrences witnessing r(l)=v+l therefore give
 rep(w):=liminf r(l)/l ≥ 1+1/λ
(with infinity when λ=0). The same inequality among the first P(l)+1 starting sites gives liminf P(l)/l≥1/λ.

The exact signed log identity is
 log₂ x_j=log₂ x_0+R_j log₂3−j+Σ_{odd m<j}log₂(1+σ/(3x_m)).
As x_m→∞, the last sum is o(j). Hence λ=log₂3·limsup(R_j/j)−1∈[0,log₂(3/2)]. Every nonperiodic positive orbit on either signed rail satisfies rep(w)≥1+1/log₂(3/2)=2.7095… and liminf P(l)/l≥1/log₂(3/2)=1.7095…. In particular a critical upper odd density log₃2 forces superlinear factor complexity and infinite repetition exponent. More generally P(l)≤Kl+O(1) implies odd upper density≥(1+1/K)/log₂3. This excludes Sturmian and quasi-Sturmian parity words directly, with no random-word assumption. Subexponential growth precludes repeated l-blocks anywhere among O(l) starting positions, not just square prefixes.

## 2. Direct binary morphic fixed points cannot be nonperiodic least-counterexample parities

A least nonconvergent positive integer n>1 cannot begin even; and prefix 10 gives T_+²(n)=(3n+1)/4<n. Thus its parity begins 11. The same holds for a non-descending n>1 on the minus rail. A direct binary morphic fixed point beginning 11 has prefixes φ^j(1)φ^j(1). If |φ^j(1)|→∞, these are arbitrarily long squares, excluded by rep≥2.7095. If those lengths stay bounded, the purported fixed-point construction either is periodic or generates no growing infinite word. Thus the direct binary substitution approach cannot encode a nonperiodic least counterexample, at arbitrary (even nonconstant) image lengths. This does not exclude large-alphabet coding or genuine cycles.

## 3. All tails of primitive binary uniform fixed points of lengths 2–23 excluded

Let w=φ^∞(b) be a primitive L-uniform binary fixed point, and suppose some suffix is the parity of a nonperiodic positive orbit. Two equal ℓ-factors in w at u<v inflate to equal L^jℓ blocks at uL^j and vL^j. Removing a fixed number of initial letters changes starts or lengths by bounded amounts. Therefore rep≤1+v/ℓ. Every repeated factor with v/ℓ≤17/10 is forbidden (3^17<2^27 gives 17/10<1/log₂(3/2)). In particular the first L-letter image must avoid all such repeats.

A repeated letter occurs within the first three symbols, with later start ≤2, so inflation gives rep≤3 and λ≥1/2. For primitive binary L-uniform substitution with a=#zeros in φ(0), b=#zeros in φ(1), stationary one-frequency is p=(L−a)/(L−a+b), b≥1 and a<L. Thus λ≥1/2 requires 2p log₂3≥3.

Enumerate admissible L-prefixes starting 0, keeping their actual factor starts. Let Z_L and O_L be their minimum zero and one counts. A fixed point beginning 0 has a≥Z_L, b≥1, hence p≤(L−Z_L)/(L−Z_L+1). Beginning 1 gives b≥O_L and a≥0, hence p≤L/(L+O_L). Both upper bounds violate 2p log₂3≥3 for every 2≤L≤23, by exact integer powers. Thus no aperiodic positive orbit can have parity eventually equal to a tail of any such substitution fixed point. It is a finite substitution-family theorem, not 23 example orbits.

Exact replay:
```js
let states=['0'];for(let L=2;L<=23;L++){
 let out=[],Z=L,O=L;
 for(let s of states)for(const b of '01'){
  let w=s+b,ok=true;
  for(let l=1;l<=L;l++){
   let v=L-l;if(!v||10*v>17*l)continue;
   if(w.indexOf(w.slice(v))<v){ok=false;break}
  }
  if(ok){out.push(w);let z=w.split('0').length-1;Z=Math.min(Z,z);O=Math.min(O,L-z);}
 }
 states=out;
 for(let [u,d] of [[L-Z,L-Z+1],[L,L+O]]){
  if(3n**BigInt(2*u)>=2n**BigInt(3*d))throw Error('surviving density');
 }
 console.log(L,states.length,Z,O);
}
```
Representative outputs: (5,1,3,2), (8,2,4,3), (13,28,5,4), (20,2729,6,5), (23,20903,6,5). The first possible scalar survival of this particular bound is L=24, not a witness.

## Archive transfers and scope

- [December fork factor complexity](https://github.com/eliottcassidy2000/math/blob/0364656193825d6e2c0467ac26679cf55bf879c0/05-knowledge/results/collatz_fork_factor_complexity_20261211.md) used coprime affine denominator receipts on the padded fork. The same marked factor read here works on arbitrary shortcut trajectories, with the actual asymptotic height determining the coefficient.
- [September Sturmian exact residue foundry](https://github.com/eliottcassidy2000/math/blob/0364656193825d6e2c0467ac26679cf55bf879c0/04-computation/experiments/collatz_procgen_20260922_transversality_sturmian.py) separates consistency of a 2-adic parity source from an ordinary positive integer.
- [September bounded-strip and Sturmian clock](https://github.com/eliottcassidy2000/math/blob/0364656193825d6e2c0467ac26679cf55bf879c0/05-knowledge/results/collatz_guards_20260921_discrepancy.md) retains the actual signed additive carry, which here has o(j) log contribution for nonperiodic integer orbits.

The next target is general coded substitutions on three or more symbols or a structural recurrence theorem for the remaining (110) CRT classes. An arbitrary least counterexample need not have a low-complexity or morphic parity word.