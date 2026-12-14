# Exact modulo-16 spread under adjacent-sign census preservation

**Scope:** frozen signed difference cones, including fixtures whose inputs and initial comparison signs come from actual consecutive primes. The alternative boards are not asserted to be actual difference cones.

The [ordered pair census](https://github.com/eliottcassidy2000/math/blob/325be8ca148381c781c749c1df35dab3e955508e/research/heraclitus_gilbreath_pair_census_run_transport_and_exact_wall_repair_20261214.md) restricts which signs can be changed. The [joint mod-16 ledger](https://github.com/eliottcassidy2000/math/blob/839c28ac6f3d65d9ca059fccc872d100f338e4ca/research/gilbreath_dyadic_wall_mod_sixteen_joint_gate_certificates_20261214.md) restricts what those changes can do. This note finds the next bit even on a census-preserving switch cube and gives an exact test for its four-color spread. This is an output-distribution result, not a lower bound on individual sign or XOR probes.

## Census-preserving switch cubes

Number comparison rows from the source, starting at 0. In each sign row pin the endpoints and consider any bank of disjoint flip masks satisfying these rules: each mask preserves counts of 00, 01, 10, 11 and no adjacent-sign edge meets supports of two different masks. Supports on different comparison rows automatically satisfy this edge condition. Any subset of the bank preserves every row's census: the changed edges for different masks are disjoint, so their integer changes add. A basic switch is to swap two opposite adjacent **interior** signs when their two exterior neighbors agree. The middle edge reverses, but the multiset of all three edges is unchanged (for example, 0010 and 0100 each have one 00, one 01, and one 10). Fixed endpoints and all other marks remain in place.

For a frozen cone with even integer inputs and baseline scalar A, write A(z) for the signed output after the switches selected by z in F₂^k. All A(z) agree modulo 4. The divided correction is exactly

    P(z) = (A(z) − A(0))/4 = Σ a_i z_i + 2 Σ_(i<j) b_ij z_i z_j  (mod 4).

Here a_i = (A(e_i)−A(0))/4 modulo 4, and b_ij = (A(e_i+e_j)−A(e_i)−A(e_j)+A(0))/8 modulo 2. Each path coefficient is its baseline contribution times a product of (1−2z_i), once per affected gate visited. Three such factors' nonconstant product vanishes modulo 16 after the even source. Repeated z_i can be replaced by z_i²=z_i on Boolean inputs. Hence baseline, singles and pairs suffice to compute P. Any two switches entirely on the same comparison row have b_ij=0, since a path crosses the row only once; keeping multiple rows is essential for this specific mixed term.

## Exact spectrum

Let B over F₂ have diagonal a_i mod 2 and off-diagonal b_ij. Then

    P(x+y)−P(x)−P(y) = 2 xᵀ B y (mod 4).

The diagonal is necessary: a linear coordinate z_i becomes x_i+y_i−2x_i y_i under XOR. Thus the matrix here is neither the interaction graph alone nor the alternating matrix of the top Boolean output bit. Put R=ker B, r=rank B, α=diag B, and S=E i^P for a uniformly chosen switch subset. The second character is D=E (−1)^P, equal to 1 if α=0 and to 0 otherwise. On R, P is additive and even. Changing variables in |S|² gives

    |S|² = E_h i^P(h) E_x (−1)^(xᵀBh)
          = 2^(−r) E_(h∈R) i^P(h).

The last factor is either 1 if P|R=0 or 0 otherwise. Translation by a radical element with P(h)=2 therefore balances the high bit at fixed low bit. Exact probabilities are

    Pr(P=c) = [1 + (−1)^c D + 2 Re(i^(−c) S)]/4.

For the phase as well, if the radical is trivial for P, split it off. On the remaining nonsingular space, split off a one-dimensional orthogonal summand whenever a vector v has B(v,v)=1; its factor is (1+i^P(v))/2. If the remaining form is alternating, take a pair e,f with B(e,f)=1 and split off its two-dimensional nondegenerate span; its factor is [1+i^P(e)+i^P(f)−i^(P(e)+P(f))]/4. Multiplying these factors gives S. This is Gaussian elimination and small blocks, not enumeration of 2^k whole boards.

In particular all four lifts are perfectly uniform iff α≠0 and P is nonzero on R. If α≠0 and r≥3, all four occur, each with probability at least 1/4 − 2^(−r/2−1)>0. A two-switch full-support example below shows rank at least 3 is sufficient, not necessary. These criteria complement the [all-layer individual probe certificate](https://github.com/eliottcassidy2000/math/blob/5864f422dd87594ba444493f8c0333998ea3a49a/research/ramanujan_gilbreath_mod16_all_layer_bipartite_certificates.md): a small certificate or a large individual-gate graph is not a statement about balanced legal switch subsets.

## Three tie-free prime-source fixtures

Coordinates (row, left center index) are zero-based. In each row of this table freeze every other sign to the strict baseline comparison sign. Read the four columns in order: neither switch, first only, second only, both.

| Consecutive prime list | Switches | Integer signed outputs | Mod 16 |
| --- | --- | --- | --- |
| 3877 3881 3889 3907 3911 3917 3919 | (0,1), (1,1) | 4, 4, −12, 28 | **4, 4, 4, 12** |
| 23819 23827 23831 23833 23857 23869 23873 | (0,2), (1,1) | 4, 12, −16, 24 | **4, 12, 0, 8** |
| 16103 16111 16127 16139 16141 16183 16187 16189 | (0,3), (2,1) | 16, −68, −88, 140 | **0, 12, 8, 12** |

The first fixture is a pure joint bit: P=2z₁z₂, both single-switch measurements vanish modulo 16, and all four layer censuses equal the original ones. Five comparisons in depth is minimal for a two-layer witness **by this adjacent-interior switch mechanism**: two distinct rows must have at least four signs, and forward row lengths decrease from N to 1. The second fixture attains every lift at rank 2 (P=2z₁+3z₂). The third displays why a fair low bit does not force all four lifts: P=3z₁+2z₂+2z₁z₂, so one low-bit fiber has no spread at all.

Reproduce the fixtures in JavaScript:
```js
const fixtures = [
 [[3877,3881,3889,3907,3911,3917,3919],[[0,1],[1,1]],[4,4,-12,28]],
 [[23819,23827,23831,23833,23857,23869,23873],[[0,2],[1,1]],[4,12,-16,24]],
 [[16103,16111,16127,16139,16141,16183,16187,16189],[[0,3],[2,1]],[16,-68,-88,140]]
];
function prime(p) {
 if(p<2)return false;
 for(let d=2;d*d<=p;d++)if(p%d===0)return false;
 return true;
}
function census(s) {
 const a=[0,0,0,0];
 for(let j=1;j<s.length;j++)a[2*s[j-1]+s[j]]++;
 return a.join();
}
for(const [p,switches,answers] of fixtures){
 const q=[];for(let z=p[0];z<=p.at(-1);z++)if(prime(z))q.push(z);
 if(q.join()!=p.join())throw Error("consecutivity");
 const g=p.slice(1).map((v,j)=>v-p[j]), sign=[];
 for(let u=g;u.length>1;){
  const d=u.slice(1).map((v,j)=>v-u[j]);
  if(d.includes(0))throw Error("tie");
  sign.push(d.map(v=>+(v<0)));u=d.map(Math.abs);
 }
 for(let z=0;z<4;z++){
  const s=sign.map(r=>[...r]);
  switches.forEach(([d,j],i)=>{if(z>>i&1){s[d][j]^=1;s[d][j+1]^=1;}});
  for(let d=0;d<s.length;d++)
    if(s[d][0]!==sign[d][0]||s[d].at(-1)!==sign[d].at(-1)||census(s[d])!==census(sign[d]))
      throw Error("census");
  let u=g;
  for(const r of s)u=u.slice(1).map((v,j)=>(r[j]?-1:1)*(v-u[j]));
  if(u[0]!==answers[z])throw Error("apex");
 }
}
```

The rank, uniformity, and full-support rules were also checked for all 16,933 polynomials of the displayed form in at most four variables, by direct histograms. Replay: iterate 4^k coefficient vectors a and 2^binom(k,2) edge masks b, enumerate P(x), and test (C₀−C₂)²+(C₁−C₃)² = 2^k |R| if P|R=0 and 0 otherwise. Check the low-bit and support criteria against the four bin counts C.

## Archive transfers and next test

The [Farey–Fano XOR correction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/farey-fano-quadratic-xor-correction.md) suggests polarizing the actual addition rule rather than ranking its raw adjacency alone. The [fault-tolerant paired Pascal guard](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fault-tolerant-parity-guards-paired-pascal-fold.md) suggests charging two physical marks together and separating their orbit from the other gates. The [face-local spectrum for Erdős #25](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erdos25-face-local-joint-residue-spectral-budget.md) suggests testing high-bit spread on each *fixed* low-bit fiber; the third fixture separates that condition from an unconditional low-bit marginal.

An actual-prime next test is to seek lower bounds for the rank on census-preserving banks traced from strict comparison rows, then separately check whether either output lift survives the original inequalities. This note proves no positive density of viable banks, no realizability under those inequalities, and no bound on the prime-2 wall or on runs.
