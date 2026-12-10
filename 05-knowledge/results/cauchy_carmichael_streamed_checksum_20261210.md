# A thin prime-prefix ledger with a full-width invisible term

The [proper-row obstruction](https://github.com/eliottcassidy2000/math/commit/662ea280eab6a93894213a3698e5d5fb8f14e694) used one optional roster for every complete marked word. The same obstruction has **linear size in the number of marks**, at fixed alphabet, and a sharp small exact interface. Proper-row indistinguishability does not require a wide interaction graph or arbitrary holes in the prime roster.

## A weighted checksum

Let \(r\) be the number of marks, \(k\ge2\) their alphabet size, and \(A_0,\ldots,A_{k-1}\) nonnegative integer polynomials supported in degrees 2 through \(G\). Write \(b_*=(k-1,\ldots,k-1)\), \(u=\lceil\log_2(k+1)\rceil\), and \(s(b)=\sum_i(b_i-(k-1))\bmod k\).

There are ordinary states \(0,\ldots,k-1\), and reserve state \(*\), encoded with \(u\) bits. Start in state 0 or \(*\). At marked position \(i\) an ordinary digit \(b_i\) sends \(a\) to \(a+b_i-(k-1)\bmod k\). The reserve has precisely one transition, on digit \(k-1\) back to itself. Every digit transition costs grade 1. At the final stage, the bank at ordinary state \(a\) and color \(c\) contains one grade-\(g\) terminal label for each unit of \([z^g]A_{c+a\bmod k}(z)\). At the reserve state there is one grade-one terminal label per color.

After dividing by the eventual forced grade and by \(z^r\) for the fixed digit costs, the complete marked-word polynomial is
\[
{\bf1}_{b=b_*}z+A_{c+s(b)\bmod k}(z).
\]
For any proper \(J\), summing over the missing marks gives
\[
{\bf1}_{b_J=(b_*)_J}z+k^{r-|J|-1}\sum_a A_a(z),
\]
independently of color. Thus every proper projection can agree even though at the complete target word \(b_*\) the spectrum is the freely prescribed \(z+A_c(z)\).

## Exact arithmetic realization

Make one selector prime row per stage, with residual 1 and debit 1 from each label of that stage. Between consecutive stages add \(u\) link rows with residual 1: a label on the left writes the bits of its output, while a label on the right writes the bitwise complement of its input. Selecting one label per stage makes all link equalities equivalent to equality of the actual state, not just to equality of the size of a state space. Only the permitted transitions occur as labels, so unused binary codes cannot enter. Stage \(i\) writes its digit into its mark; the final stage writes its color into the color row.

This uses \(r(u+2)+2\) designated rows, and each optional label touches at most \(2u+2\) of them. There are exactly \((k+1)+(r-1)(k^2+1)+k+k\sum_a A_a(1)\) optional labels: the first term is the first stage, the second the remaining digit stages, and the last two terms are reserve and ordinary terminals. At every inter-stage cut there are at most \(k+1\) feasible interface states, independent of \(r\).

Use the same full-prefix realization with all row primes of grade \(>r+G\). Prescribe exact nonnegative debits by the Chinese remainder theorem, and place one **distinct** optional prime per label in a common \((X,2X)\) by the [fixed-progression prime number theorem](https://arxiv.org/abs/2108.10878). Let \(W\) be all odd primes through \(2X\) excluding the optional and designated primes. For \(L_q(S)=\sum_{p\in S}v_q(p-1)\), put \(v_w(D)=1+L_w(\text{entire prefix})\) for \(w\in W\); for each designated \(q\) put \(v_q(D)=L_q(W)\) plus the specified residual; give optional prime rows exponent zero. All \(W\) is forced and can balance its own rows by self exponents. No optional prime divides the predecessor of any prefix prime. Write \(C\) for the grade paid for \(W\). No designated prime can serve as an absorber through total grade \(C+r+G\). Thus the selector and link equations really implement the machine over the complete numerical prefix, with one support per labeled path. Changing color multiplies the odd target by a power of just the color prime. There is no size claim for \(X\) and no control over larger primes.

## Exact interface rank

Take \(A_0=z^2\) and all other \(A_a=0\), fix color 0, and split the visible word into two consecutive segments of lengths at least two. The matrix of normalized complete grade polynomials is
\[
M_{v,w}(z)=z^2{\bf1}_{s(v)+s(w)=0}+z{\bf1}_{v=v_*,\,w=w_*}.
\]
The checksum term has rank \(k\) over \(\mathbb Q(z)\); the reserve adds at most one. On each side choose one representative per checksum, choosing for checksum zero a non-reserve representative (replace the first two digits \(k-1,k-1\) by \(0,k-2\)). Append the reserve word. Subtract the existing checksum-zero row from the appended row, and likewise for the appended column. The \((k+1)\)-minor becomes a \(z^2\) times permutation block and a separate entry \(z\), with determinant \(\pm z^{2k+1}\). Thus any exact separable linear summary \(\sum_{\ell=1}^s L_\ell(v,z)R_\ell(w,z)\) needs **\(k+1\)** terms, and the machine attains it. This is not a complexity lower bound for arbitrary algorithms. It explains why small exact joint frontiers can succeed when all proper projected counts fail.

More generally the exact rank is \(1+k-\deg\gcd(F(t),t^k-1)\) over \(\mathbb Q(z)\), where \(F(t)=\sum_a A_a(z)t^a\). Indeed, before the representative subtractions the ordinary block has entries \(A_{c+i+j}(z)\); after a cyclic shift and a reversal it is the multiplication matrix of \(F\) in \(\mathbb Q(z)[t]/(t^k-1)\). A polynomial multiplier has nullity \(\deg\gcd(F,t^k-1)\) by factoring out the gcd. The subtractions isolate the independent reserve entry as before. This sharpens the rank-only test suggested by the seminar’s higher-order Frobenius pencil: when several grade profiles cancel a Fourier mode, the corresponding summary dimension really can vanish. This is a statement about linear rank over a field, not nonnegative state number or exact realizability of a smaller positive automaton.

## Replay

This checks the actual complementary bit equality on candidate transitions independently of the claimed checksum. It checks all words and colors, then all proper marginal counts at every visible setting. It checks 6,640 full word/color pairs and 3,840 proper marked fibers.

~~~js
let checked=0, projected=0;
const mod=(x,k)=>(x%k+k)%k;
for(let k=2;k<=4;k++)for(let r=2;r<=5;r++){
 const u=Math.ceil(Math.log2(k+1)), R=k, m=k-1;
 const bit=(a,j)=>(a>>j)&1;
 const eq=(a,b)=>Array.from({length:u},(_,j)=>bit(a,j)+1-bit(b,j)).every(x=>x===1);
 const A=Array.from({length:k},(_,j)=>[0,0,Number(j===0),j]);
 const T=Array.from({length:r},(_,i)=>{
  const t=[[R,m,R]];
  for(let a=0;a<(i===0?1:k);a++)for(let b=0;b<k;b++)t.push([a,b,mod(a+b-m,k)]);
  return t;
 });
 const proj=new Map();
 for(let id=0;id<k**r;id++){
  const b=Array.from({length:r},(_,j)=>Math.floor(id/k**j)%k);
  let ends=[-1];
  for(let i=0;i<r;i++)ends=ends.flatMap(prev=>T[i].filter(([a,d])=>d===b[i]&&(i===0||eq(prev,a))).map(t=>t[2]));
  const hist=Array.from({length:k},(_,c)=>{
   const h=[0,0,0,0];
   for(const prev of ends)for(let a=0;a<=k;a++)if(eq(prev,a)){
    if(a===R)h[1]++;else A[(a+c)%k].forEach((v,g)=>{h[g]+=v;});
   }
   const w=A[mod(c+b.reduce((s,d)=>s+d-m,0),k)].slice();
   w[1]=Number(b.every(d=>d===m));
   if(String(w)!==String(h))throw Error("full word");
   checked++;return h;
  });
  for(let J=0;J<(1<<r)-1;J++){
   const key=J+":"+b.filter((_,j)=>(J>>j)&1).join(",");
   if(!proj.has(key))proj.set(key,Array.from({length:k},()=>[0,0,0,0]));
   const p=proj.get(key);
   hist.forEach((h,c)=>h.forEach((v,g)=>{p[c][g]+=v;}));
  }
 }
 for(const p of proj.values()){
  if(p.some(a=>String(a)!==String(p[0])))throw Error("proper projection");
  projected++;
 }
}
console.log(checked,projected);
~~~

Three fresh archive transfers: [March's tournament master decomposition](https://github.com/eliottcassidy2000/math/commit/3e2ad694449a516c0e1eb47528d4f58414b4ed64) collapses a cycle-type tuple to one sufficient statistic, here the running residue. [August's signed Pell clock](https://github.com/eliottcassidy2000/math/commit/d52cd60cf570fb0d6e1a0cb1bc43e0045b2e1bf6) keeps a constant carry along prefixes; the transferable part is retaining the actual link state, not the Pell law. [November's tournament residue/monoid split](https://github.com/eliottcassidy2000/math/commit/a76d055e2538c940255f37db00345339a6b92d5b) distinguishes obtaining all residues from recovering hidden generators, just as complete proper projections need not recover the full word.

The seminar's Vandermonde padding prompted compression; its jointly disjoint threshold and small cyclotomic pencil prompted proving a sharp interface rank. The next Carmichael question is arithmetic: can the genuine low-grade suppliers beyond a prime cutoff be made to respect a compact exact interface or be shown to give a one-unit escape? The finite machine does not constrain them.
