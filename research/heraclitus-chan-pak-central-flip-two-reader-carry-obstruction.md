# A count-changing apex flip cannot keep both marked cover readers below degree one million

[Chan–Pak's range conjecture](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) asks whether Hamilton-path counts of tournaments realize every positive odd integer apart from 7 and 21. A tower-style step would change the exact count but leave a reusable marked interface. The [existing central-apex switch](https://github.com/eliottcassidy2000/math/blob/982aa4ff7dd88790aaad96ab0bf1cd4edc1aa95c/05-knowledge/results/chanpak_fringe_invariants_20261117/UNIT_SEAM.md) does this for the two-cover evaluation: arbitrarily long shared high bits are allowed, the Hamilton count changes by 12, and P₂ stays fixed. The P₃ reader sees that switch.

For a transitive spine with one apex, flip one marked central apex arc, and compare the two binary wing addresses at that arc. If the highest bit where the addresses differ is at a place n≤1,000,000, then **either P₂ or P₃ changes, or the Hamilton count itself is unchanged**. This is a bound on the highest *differing* address bit, not on the number of vertices. It is not an obstruction to other tournament operations or a proof of the conjecture.

## The exact marked polynomial

Write A(X)=Σ c_j X^j with c_j∈{−1,0,1} the right-minus-left binary wing difference. The [literal inversion-distance formula](https://github.com/eliottcassidy2000/math/blob/982aa4ff7dd88790aaad96ab0bf1cd4edc1aa95c/05-knowledge/results/chanpak_fringe_invariants_20261117/UNIT_SEAM.md) gives the signed change of the ordered q-slot cover evaluation P_q as a nonzero scale depending on q and spine length times
```
A(1+1/q)+A(1−1/q).
```
In particular q=1 gives the Hamilton response A(2)+A(0). The constant term has two contributions, accounting for the adjacent-inversion correction. The old left/right pair (20,32) has polynomial X⁵−X⁴−X²: P₂ is unchanged and A(2)+A(0)=12.

Let E(Y)=Σ_i e_iY^i with e_i=Σ_(j≥2i) binom(j,2i)c_j. Twice E(1/q²) is the marked response before its nonzero scale. Neutrality for q=2,3 means **(36Y²−13Y+1) divides E in Z[Y]**, by the two rational roots and Gauss's lemma. More generally, neutrality for distinct integer q≥2 in S forces the leading coefficient of nonzero E to be divisible by Π_(q in S) q².

Normalize c_n=1. If n is even, E has leading coefficient 1, impossible. If n≥3 is odd its leading coefficient is n+c_(n−1), so no joint switch occurs below n=35, and the only candidate residues are n≡±1 mod 36. Degree one is special: E vanishes only for A=±(X−1), which gives zero Hamilton response. For the two highest coefficients the divisibility test has period 1296 in n: both top diagonals use binomial orders at most three, unchanged modulo 36 after shifting n by 1296, and the leading quotient changes by 36. The only survivors modulo 1296 are
```
1,251,359,361,467,469,719,827,829,935,937,1079,1187,1295.
```
The first possible degree from these two tests is 251 (the representative 1 itself is the count-neutral degree-one case).

## Complete top-down certificate through one million

For k=(n−1)/2, peel the integer quotient from E's high end. At slot i, every c_j with j≥2i+2 is fixed. Try just the nine choices for c_(2i+1),c_(2i). If Q is the quotient polynomial, its next coefficient satisfies
```
e_i + 13 Q_(i−1) − Q_i = 36 Q_(i−2).
```
The left side must be divisible by 36 for i≥2 and vanish at i=1,0. In the complete replay through degree 1,000,000, the counts of surviving partial assignments after successive quotient places are 55,554; 13,885; 3,482; 866; 221; 45; 8; **0**. No branch reaches the bottom tests.

```js
function bin(n,k){let v=1n;for(let j=1;j<=k;j++)v=v*BigInt(n-j+1)/BigInt(j);return v;}
const N=1000000, tally=Array(12).fill(0);
for(let n=35;n<=N;n+=2){
 if(n%36!==1 && n%36!==35)continue;
 const k=(n-1)/2,c=[],b={};
 function scan(i,depth){
  tally[depth]++;
  let h=0n;
  for(let j=0;j<c.length;j++)if(c[j])h+=BigInt(c[j])*bin(n-j,2*depth+1-j);
  for(let a=i===k?1:-1;a<=1;a++)for(let z=-1;z<=1;z++){
   const d=h+BigInt((2*i+1)*a+z)+13n*(b[i+1]??0n)-(b[i+2]??0n);
   if(i<2){if(d===0n)throw Error("unexpected bottom");continue;}
   if(d%36n)continue;
   b[i]=d/36n;c.push(a,z);scan(i-1,depth+1);c.pop();c.pop();
  }
 }
 scan(k,0);
}
if(tally.slice(1,9).join()!=="55554,13885,3482,866,221,45,8,0")throw Error(tally);
```
The replay uses b[i]=Q_(i−2). It rejects any surviving bottom candidate, which suffices because no branch comes close. The [broader uniform-context reconstruction](https://github.com/eliottcassidy2000/math/blob/982aa4ff7dd88790aaad96ab0bf1cd4edc1aa95c/05-knowledge/results/session176_tournament_information_20261104/information/PROOF.md) explains why a single reusable scalar need not retain everything the next extension can read. Here two concrete evaluations impose an arithmetic carry budget on one particular flip. A renewable exact-count move with wider freedom remains open.
