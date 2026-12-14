# Even-ternary square queries: exact linear relaxation and rigidity at depth nine

The exact physical query budget modulo \(3^{2a}\) is known through depth nine. [Riemann's signed digit filter](https://github.com/eliottcassidy2000/math/blob/2789af8ff5f29ad959b3aed4b4d7a84a0d501bae/research/gilbreath_even_ternary_chamber_budget_signed_digit_polynomial_20261214.md) gives the lower bound \(r+\lceil(r-2)/7\rceil\) at every depth. This note gives a matching bank of **arbitrary endpoint-normalized linear queries** (not necessarily physical) at every depth, plus a structural classification of **every** successful physical ten-query endpoint transcript at depth nine. In particular the first unresolved physical budgets are compiler questions, not a larger lower bound for general linear square probes.

## Exact relaxed bank, including all even powers

Take the independent raw probes \(U=x_1-x_r,\ V=x_1+x_r,\ V+x_i\) for \(1<i<r\). Break the \(r-2\) interiors into blocks \(B\) of size \(\ell\le7\). For each block add the single raw probe
\[
 V-\sum_{i\in B}x_i =(\ell+1)V-\sum_{i\in B}(V+x_i).
\]
All probes have exact endpoint coefficients of magnitude one. On the common-square-one cube mod 9, write each independent read as \(1-2\epsilon\), and let \(j\) be the number of flipped interior reads in the block. The added read passes exactly when \(S=(\ell+1)\epsilon_V-j\) is 0 or 1 mod 9. For \(\epsilon_V=0\), the only allowed \(j\) is 0 because \(0\le j\le7\). For \(\epsilon_V=1\), the only allowed \(j\) is \(\ell\), since \(1\le \ell+1-j\le8\). Therefore every interior read has the sign of \(V\); \(U\) and \(V\) are free. These are exactly the four signed endpoint-axis inputs.

The basis determinant is a unit mod 3, so when the common square is zero mod 9 the whole input is divisible by 3. At every even power, strip the common input valuation first. If the resulting comparison precision is positive, it is again even, so the mod-nine bank identifies one primitive endpoint axis. Normalize each probe at that endpoint. All raw reads are congruent to the same unit mod 3; equality of their squares forces equality of the normalized raw reads at full residual precision. Inverting the basis gives the same endpoint axis at that precision. The bank thus uses \(r+\lceil(r-2)/7\rceil\) reads, and the signed-filter lower bound (whose proof only requires the raw endpoint coefficients \(\pm1\)) proves optimality even for adaptive exact strategies. This says nothing about whether the displayed coefficient rows can be synthesized as comparison chambers modulo 9.

## Transcript parity and the unique saturated dependence at depth nine

On the all-one transcript of \(e_1\), orient every physical query so its first coefficient is 1. Scale down to mod 9 if the decision precision is a higher even power. Let \(N=r+k\) be the number of reads on this path, and \(\tau\) the number whose last coefficient is −1. Choose any \(r\) independent queried rows (they exist by the endpoint-transcript argument), and partition their sign coordinates into sets \(P,T\) according as the last coefficient is positive or negative. The four accepting sign vectors are the all-plus vector, the endpoint sign vector \(v\) (negative just on \(T\)), and their negatives.

Riemann's signed product filter has values \(1,(-1)^\eta,(-1)^k,(-1)^{k+\eta}\) on these four vectors respectively, where \(\eta=\tau-|T|\) is the number of negative-last-coefficient *extra* rows. In the unique multilinear Fourier basis on the sign cube over \(\mathbf F_3\), the coefficient for \(I\) is nonzero exactly when \(|I|\equiv k\bmod2\) and \(|I\cap T|\equiv\eta\bmod2\): summing the four values against the sign monomial gives the product of the two parity selectors. Since each endpoint sign type occurs in an independent basis, the exact degree is
\[
 r-[\tau\text{ odd}]-[N-\tau\text{ odd}].
\]
Thus the signed-degree inequality refines to \(7k\ge r-[\tau\ \mathrm{odd}]-[N-\tau\ \mathrm{odd}]\). At saturation \(r=7k+2\), both endpoint-sign types occur an odd number of times globally. This refinement knows the actual **queried endpoint signs**, not just the number of rows.

Now take \(r=9,k=1\), and write \(u_i\) for the extra row's coefficients mod 9 in the independent basis. The degree-seven coefficient for any seven-element subset \(I\) of cube coordinates is a fixed nonzero scalar times \(\prod_{i\in I}(u_i\bmod3)\). To see this, the degree-three leading part of the high digit \(\binom{\sum u_i\epsilon_i}{3}\bmod3\) is the weighted elementary symmetric function of degree three. In the signed digit filter only its square times the low digit contributes at degree seven. Assigning one singleton and two labeled triples to seven distinct variables has multiplicity \(7\binom63=140\), a unit mod 3. Passing from bits to sign variables rescales by units and leaves the stated product structure.

The parity rule says a seven-coordinate coefficient is nonzero exactly when the omitted pair contains one from each sign type. If both types had at least two coordinates, every coordinate would occur in some such coefficient, so each \(u_i\) would be a unit. Then *every* seven-coordinate coefficient would be nonzero, including one omitting two of the same type, a contradiction. Consequently one type occurs at exactly one basis coordinate. The extra row has the majority type (otherwise the global counts would both be even), and its coefficient at that singleton is **zero modulo 9**, not merely modulo 3. To verify the last statement, compare its raw value on the signed endpoint with only that singleton flipped (use the negative endpoint if necessary). This is 1 since the extra row has the majority type, so twice the singleton coefficient is zero.

The other eight coefficients sum to 1 and form a zero-sum-free sequence in \(\mathbf Z/9\): a nonempty zero-sum subset would preserve a raw one without being one of the endpoint sign patterns. A zero-sum-free sequence of length eight in a cyclic group of order nine consists of eight equal generators. Indeed its nine prefix sums in any order are distinct and hence exhaust the group. Swapping neighboring entries only changes one prefix, which must stay the same to exhaust the group. The common value is −1 because the total is 1. So, up to orienting the rows at \(e_1\), **every successful ten-read endpoint transcript splits 9+1 by endpoint ratio, and the nine majority rows sum to zero modulo 9**. In its basis the extra row is minus the sum of the other eight majority rows. Conversely, for a rank-nine bank that has that dependence and split, the singleton is free and the eight majority signs must all match, so it is a correct bank. This certifies the published depth-nine physical bank and sharply restricts what to search for when synthesizing new banks.

## Sources and replay

The atlas [local edits versus reads](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/README.md) suggested keeping the full endpoint transcript, including sign types. Historical draws: [July Lonely Runner parity pairing](https://github.com/eliottcassidy2000/math/blob/b332558f09d2043cdb554608c7b0a13ee74e1347/04-computation/lean/TournamentH7/TournamentH7/LRCParityPairing.lean) for exact complementary sign counting; [blue tournament reflection](https://github.com/eliottcassidy2000/math/blob/569c4e77cde10ef8130bf289a682648efb6edf15/01-canon/theorems/THM-790-blue-parity-law-proved.md) for separating the odd and even components under reversal; [March ordered path partitions](https://github.com/eliottcassidy2000/math/blob/38b465337b9b8c338e918c6d250599d6152c5275/04-computation/sigma_general_formula.py) for counting labeled internal blocks before passing to the leading coefficient. These are transferred counting methods, not an identification of the chamber compiler with those systems.

The replay verifies 524,280 cube corners through depth 18 and the majority dependence of [Kaczynski's physical bank](https://github.com/eliottcassidy2000/math/blob/d9eff01feea41d04e7dc45a432a6ccbd762f6f6a/research/gilbreath_even_ternary_power_chamber_query_exact_depth_nine_20261214.md). It does not solve the genuine-chamber scale-up, the distinct cubic facet correction on the 64-board, or the prime-wall conjecture.

```javascript
const mod=(x,p=9)=>(x%p+p)%p;
const B=["172044071","153275471","170775721","127440201","177432831","177405001","148634301","155865401","127007478","116126881"].map(s=>[...s].map(Number));
const u=B[0].map((_,i)=>mod(B.filter(row=>row.at(-1)===1).reduce((a,b)=>a+b[i],0)));
if(u.some(Boolean))throw Error(JSON.stringify(u));
let checks=0;
for(let r=3;r<=18;r++)for(let n=0;n<2**r;n++){
 const e=Array.from({length:r},(_,i)=>(n>>i)&1);
 let okay=true;
 for(let j=2;j<r;j+=7){
  const b=e.slice(j,j+7),s=mod((b.length+1)*e[1]-b.reduce((x,y)=>x+y,0));
  if(s!==0&&s!==1)okay=false;
 }
 if(okay!==e.slice(1).every(x=>x===e[1]))throw Error(JSON.stringify({r,n}));
 checks++;
}
console.log({checks,depth9MajoritySum:u});
```
