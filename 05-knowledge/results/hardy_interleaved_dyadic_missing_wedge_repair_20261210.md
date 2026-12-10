# Repairing the missing dyadic wedge in the interleaved tournament family

The [original two-letter word](hardy_interleaved_suffix_exponential_count_family_20261210.md) reaches [every target away from 2 and 3](hardy_interleaved_modular_coverage_20261210.md), but misses an entire odd class mod 8. Two small literal suffixes repair **every odd residue at every dyadic precision**, using no letter singular mod 3. This is a dyadic theorem, not a simultaneous CRT or logarithmic word-length theorem.

## Exact mod-8 hole

After a nonempty word in the original transitive/cyclic alphabet, U≡0 mod 8; the first coordinate D is multiplied mod 8 by 1 or 3 at each step (including the first, since U starts at 4). Hence both scalar completions see only 1 or 3 mod 8. The empty word contributes at most 5 (one final singleton) and 1 (two). In either case 7 mod 8 is genuinely missing. No even target is needed: every tournament Hamilton path count is odd.

## Two small moves

Keep the same rule of two singleton grafts before appending any ordered suffix. A suffix with readouts (H,P₂) acts on (D,U) by [[H,2H],[2P₂,2P₂]], and resets E=0. Use:
- A: the transitive triple, (H,P₂)=(1,8);
- C: the [four-vertex tournament](session225_graft_recovery_20261108/PROOF.md) with outgoing masks [8,1,3,6], (H,P₂)=(5,32);
- F: the five-vertex tournament with outgoing masks [6,28,24,17,1], (H,P₂)=(11,100), by the subset replay below.

All are units mod 3. From the initial (1,4) apply A once to get v=(9,80), and either keep v or apply F once to get v′=(1859,17800). Their scalar completion values h_0=D+U are 1 and 3 mod 8; both have U≡0 mod 8. Then repeat C, whose matrix is [[5,10],[64,64]], and use the one-singleton strong completion.

## Deep digits and a uniform construction

The C characteristic polynomial X²−69X−320 has a unique odd 2-adic root λ and an even root μ, by simple-root lifting mod 2. The even root has valuation 6 from λμ=−320, so λ≡5 mod 8. For either starting vector the scalar sequence admits h_j=aλ^j+bμ^j with integral 2-adic a,b because λ−μ is a unit. Also h_1≡5h_0 mod 8, implying a≡h_0 mod 8. After j≥ceil(e/6) the contracting term vanishes mod 2^e.

For e≥3, λ has order 2^(e−2) modulo 2^e. Indeed v₂(λ²−1)=3, and each further squaring increases the valuation by one (the factor x+1 has valuation one once x≡1 mod 8). Its powers fill precisely the two classes 1 and 5 mod 8, which together have size 2^(e−2). For the two choices of prefix, aλ^j fills respectively classes {1,5} and {3,7}. A full window of 2^(e−2) consecutive j after burn-in therefore covers every odd target. The construction chooses an exponent by a binary digit lift or by scanning that certified window. Smaller e follow by reduction. The final rooted tournament is strong by the same singleton-completion argument as the original interleaved word.

## Exact finite replay

```js
function HP(mask){
 const n=mask.length,N=1<<n,H=Array(N).fill(0);
 const V=Array.from({length:N},()=>Array(n).fill(0));H[0]=1;
 for(let m=1;m<N;m++)for(let i=0;i<n;i++)if(m>>i&1){
  const r=m^(1<<i);
  V[m][i]=r?V[r].reduce((s,y,j)=>s+((mask[j]>>i&1)?y:0),0):1;
  H[m]+=V[m][i];
 }
 return [H[N-1],H.reduce((s,y,j)=>s+y*H[(N-1)^j],0)];
}
if(HP([6,28,24,17,1]).join()!=="11,100")throw Error("suffix readouts");
const A=[1,2,16,16], C=[5,10,64,64], F=[11,22,200,200];
const apply=([a,b,c,d],[x,y],q)=>[(a*x+b*y)%q,(c*x+d*y)%q];
for(let e=3;e<=18;e++){
 const q=2**e,burn=Math.ceil(e/6),period=q/4,V=apply(A,[1,4],q),reached=new Set();
 for(const seed of [V,apply(F,V,q)]){
  let x=seed;for(let j=0;j<burn;j++)x=apply(C,x,q);
  for(let j=0;j<period;j++){reached.add((x[0]+x[1])%q);x=apply(C,x,q)}
 }
 if(reached.size!==q/2||[...reached].some(x=>!(x%2)))throw Error("dyadic gap");
}
console.log("all odd residues verified to 2^18");
```

Together with [Cauchy's separate ternary/septimal word](cauchy_chan_pak_interleaved_word_3_7_20261210.md), this diagnoses both low-prime failures of the original alphabet and supplies local repairs. The next question is whether a single positive word can preserve those repairs while solving a coprime-to-six target bank, and what word length the joint task costs.
