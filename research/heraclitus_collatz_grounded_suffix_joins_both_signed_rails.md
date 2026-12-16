# Collatz paired parity cylinders: exact grounded first joins on both signed rails

[Parmenides's power-completion lemma](https://github.com/eliottcassidy2000/abstract-structures/blob/d0feb7d2e2183eb96858fe6df528fa8716ba751e/concepts/guarded-computation/collatz-parity-power-completions-and-smooth-height-obstruction.md) fills one parity cylinder with known convergent positives. [Euler's ternary clock](https://github.com/eliottcassidy2000/math/blob/e2d8ea2eb1256a356f4d159e9a089765fee72e8b/research/collatz-parity-tilings-cooling-lag-and-smoothing-obstruction.md) synchronizes cooling paths into fixed seeds, but distinguishes that marked arrival from the first meeting. Here we keep the seed *cylinders* and change the seeds within them. We get an exact test for many cylinders simultaneously, the true first meeting of every pair rather than just a marked arrival, and transfer the complete test between the positive magnitudes of 3x+1 and 3x−1.

For epsilon in {+1,−1}, let T_epsilon divide even values by 2 and send an odd x to (3x+epsilon)/2. For a length-m word w in chronological parity order, let s(w) count its odds, and define C(w) by starting at zero and replacing C by 3C+2^j at each odd step j, leaving it unchanged at even steps. Then on that cylinder,
\[
2^m T_\epsilon^m(x)=3^{s(w)}x+\epsilon C(w).
\]
The parity words of length m give a bijective labeling of residues mod 2^m on either rail: on a prefix's residue class, increasing x by 2^m changes the endpoint by the odd number 3^s, so the next guard picks one of the two lifts. In particular, the inverse affine formula for a target y is a genuine positive orbit whenever x=(2^my-epsilon C)/3^s is positive and integral. To see it is in the right residue, compare with any representative realizing w and use that 3^s is invertible mod 2^m.

## One ternary compatibility test, and a full sign transfer

Seek a *shared* target y=2^a with a≥2. If s=0 there is no restriction. Otherwise 3 does not divide C (read the last odd step), and 2 generates the units mod 3^s: it has order two mod 3, and v_3(4^{3^j}-1)=j+1 by cubing. Thus the condition
\[
2^{m+a}\equiv\epsilon C(w)\pmod{3^{s(w)}}
\]
gives one phase A_epsilon(w) mod P_w=2·3^{s(w)−1}. For s=0 take period one. Because all periods form a divisibility chain, choose one word of largest positive odd count S. A whole finite bank is compatible iff the phase of that pivot agrees with each other phase after reduction mod its own period. In this case every exponent in the resulting class, once large enough for positivity and a≥2, supplies a bank of genuinely convergent positive representatives. For S=0 the sole length-m word is all zero.

Flipping epsilon changes a phase at s>0 by P_w/2=3^{s−1}; this is multiplication by −1 in the local unit group. If s≤S, the largest half-period 3^{S−1} reduces to 3^{s−1} mod P_w, since their difference is divisible by 2·3^{s−1}. Thus **the compatible banks are identical on both rails**, and the entire admissible exponent phase is shifted by exactly half the largest period. This works for any finite bank, not only two comparable words.

## Ordered suffixes give the first actual meeting, not just a label

All representatives hit 2 at their first entry into {1,2}, at time m+a−1: after their shared value 2^a they have a−1 halvings, and if they entered earlier the closed set {1,2} could not yield 2^a≥4. Therefore any common vertex reached on the two initial arms must be reached at the same time. An asynchronous common vertex before the first synchronized meeting would have two different remaining times to the same terminal set, impossible. At aligned time j≤m they coincide exactly when w[j:m] agrees: forward deterministic motion forces equality of the suffix if vertices agree; equality of suffixes and final value gives equality of vertices by the injective inverse affine branch. Hence the first meeting is exactly time **m minus the length of the longest common suffix**. The entire marked merge tree of the bank is the reversed suffix trie with actual positive vertices and with the true first-merge levels. An arbitrary terminal y≥4 known to reach {1,2} can replace 2^a in this argument if it passes the same integrality ball y≡epsilon·2^{-m}C(w) mod 3^s. The special power target gives a closed-form supply.

## The three boundary pairs (not claimed to be square-join arms)

Use m=2 and m=5 for the last residues before the dyadic boundaries 4 and 32, and m=4 to retain the complete four-bit addresses of 10 and 11. Words are read left to right in time.

| Seed residues | m | Words | Plus exponent phase | Minus exponent phase | Exact first meeting of these representatives |
|---|---:|---|---|---|---:|
| 3,4 | 2 | 11 / 00 | 3 mod 6 | 0 mod 6 | 2 |
| 10,11 | 4 | 0100 / 1101 | 7 mod 18 | 16 mod 18 | 4 |
| 31,32 | 5 | 11111 / 00000 | 81 mod 162 | 0 mod 162 | 5 |

For example at the middle plus phase a=7 the actual positive starts are 682 and 75, with no earlier meeting, joining at 128 after four steps. The last row is different from Euler's failed equal arrival *into the original* 31/32 arms at 8: at a=81 we produce members of the two original dyadic cylinders, not the two original vertices. It also has nothing to do with the separate equal-(32,32) square-join witnesses. It is important not to conflate a word, its smallest representative, and the full positive family it labels.

**The topological limit test.** In the closure of the graph of the first terminal time in Z_2×(nonnegative integers with a point at infinity), each finite-height site is isolated (T_epsilon(x)≥x/2 for positive integer x, so first terminal time ≤K implies x≤2^{K+1}). The pairs constructed above, as a increases by their period, converge in this closure to distinct addresses (-epsilon C(w)/3^s, infinity) for distinct words. Their first joins converge to the corresponding shared suffix address at the exact same finite step: 2^a tends to zero dyadically. Thus ambient gluing preserves the ordered junction but does **not** imply that a marked positive address remaining at height infinity is absent. In fact arbitrarily large *certified terminating* representatives in every cylinder imply that the entire dyadic boundary is already in the closure of the terminating graph. This is the concrete comparison with [the archived horned-sphere path towers](https://github.com/eliottcassidy2000/math/blob/2448e9a1cb8fcb2f5d054b2ae888d3c56147d310/research/alexander_horned_sphere_tournament_commutator_towers_20261213.md): bonding order matters, but the presence of a limit layer is not a statement about a marked interior integer. No claim that the shift has an exotic smoothing, or that Collatz is proved.

Independent exact replay checked all word pairs through length six: 697 compatible distinct pairs per rail. It compared the first meeting and terminal target against each affine inverse, and verified the opposite-phase formula. A complete replay follows.
```js
const T=(x,e)=>x&1n?(3n*x+e)/2n:x/2n;
for(const e of [1n,-1n]){
 let count=0;
 for(let m=1;m<=6;m++){
  const n=1<<m,K=1n<<BigInt(m),W=[];
  for(let w=0;w<n;w++){
   let C=0n,P=1n;
   for(let j=0;j<m;j++)if((w>>j)&1){P*=3n;C=3n*C+(1n<<BigInt(j));}
   const p=P===1n?1:2*Number(P/3n);
   const phase=(sign)=>{let a=0;while(a<p&&(K*(1n<<BigInt(a))-sign*C)%P!==0n)a++;
    if(a===p)throw Error("no phase");return a};
   const q=phase(e);
   if(p>1&&phase(-e)!==(q+p/2)%p)throw Error("opposite sign");
   W.push({C,P,p,q});
  }
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
   const a=W[i],b=W[j];
   if(Math.abs(a.q-b.q)%Math.min(a.p,b.p))continue;
   const A=BigInt((a.p>=b.p?a.q:b.q)+10*Math.max(a.p,b.p));
   const y=1n<<A;
   let x=(K*y-e*a.C)/a.P,z=(K*y-e*b.C)/b.P, meet=null,r=m;
   while(r>0&&((i>>(r-1))&1)===((j>>(r-1))&1))r--;
   for(let k=0;k<=m;k++,x=T(x,e),z=T(z,e)){
    if(k<m&&((x&1n)!==BigInt(i>>k&1)||(z&1n)!==BigInt(j>>k&1)))throw Error("guard");
    if(x===z&&meet===null)meet=k;
    if(k===m&&(x!==y||z!==y))throw Error("terminal");
   }
   if(meet!==r)throw Error("suffix");count++;
  }
 }
 if(count!==697)throw Error("count");
}
```
