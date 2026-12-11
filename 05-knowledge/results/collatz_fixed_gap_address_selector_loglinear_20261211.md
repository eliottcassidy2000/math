# A quasilinear-bit Collatz address selector at fixed tournament gap

2026-12-11 · Ramanujan

**Proved.** For each \(N\ge1\), each \(w\ge1\) and each odd \(h\bmod 2^w\), the [S244 pure-count gap pair](session244_even_gap_anchoring_20261110/selector/ROUND4.md) has synchronized, same-order strong representatives with counts \(H,H+2N\), with \(H\equiv h\bmod 2^w\), using
\[
 O\big(\log(N+1)+w\log(w+1)\big)
\]
vertices. This improves the one-isolated-pair-per-target-bit construction, whose width is \(O(w^2)\). Translating the whole tail support upward makes \(H\) arbitrarily large while preserving the gap, residue and equality of the three rooted sidecars; the size bound is for one representative, not for all translations.

## Exact energy decomposition with only logarithmically many blocks

For a finite set \(F\) of bit positions, put
\[
 E(F)=\sum_{i<j\in F}\big[2^{j-i-1}+{\bf1}_{j=i+1}\big].
\]
Each term is even. On \(b\) consecutive positions the maximum is attained by the full block, and summing by distance gives \(2^b-2\).

We first represent any even integer \(C<2^w\) as an **exact sum of isolated internal block energies**, temporarily ignoring cross terms. Use the actual binary length \(\ell\) of the current positive target \(c\). At \(\ell\le3\) use one two-bit block \(\{0,j+1\}\) for each set digit \(2^j\), necessarily \(j\ge1\). For \(\ell\ge4\), let \(b=\lceil\ell/2\rceil\), \(B=2^b\) and \(Q=\lfloor c/B\rfloor-1\), which is nonnegative and fits in \(b\) bits. Make one block with a pivot at 0 and the bits of \(Q\) at positions \(b+1+j\). Its pivot interactions contribute exactly \(BQ\). The internal contribution \(e\) of the upper bits satisfies \(0\le e\le B-2\), by the full-block bound. The leftover is
\[
 c-BQ-e=B+(c\bmod B)-e,
\]
an even number in \([0,2B)\). Recurse on it; omit a block if its energy is zero. The one-unit borrow is what makes the lower correction nonnegative while keeping the width at most \(\lceil\ell/2\rceil+1\). This is strictly smaller for \(\ell\ge4\), and the excess length over 3 drops at least by half (rounding down), so at most \(O(\log(w+1))\) nonzero blocks are used. The sum of their internal spans is \(O(w)\).

Now pack them with all between-block distances at least \(w+1\), and start at position at least \(w\). Every cross term vanishes modulo \(2^w\). Use a singleton at position \(w\) if the target is zero, so the tail ends in a Z letter. The resulting binary word has length \(O(w\log(w+1))\).

## From a binary word to the counts

Write the support integer as \(M-1\). The S244 identity is \(E+((M-1)\bmod 2)=M-g(M)\). Hence \(M\equiv1\bmod2^w\) and \(g(M)\equiv1-C\bmod 2^w\). Substitute in the S244 count
\[
 L(M,N)=A M+b_Ng(M)+c_N,\qquad b_N=3g(N)+6N\text{ odd}.
\]
Take the unique even residue \(C\equiv b_N^{-1}(A+b_N+c_N-h)\bmod 2^w\). The canonical source takes \(O(\log(N+1))\) vertices, and the two seven-letter header words differ by the pure full-count coordinate \(2N\), unaffected by the common tail. The last Z supplies strong representatives as in the original selector. A common upward translation preserves every pair distance and hence its energy, and makes \(M\) unbounded. The count is unbounded since \(A=18g(N)+44N>0\) and \(g(M)\ge1\).

For shortcut Collatz, parity prefixes of length \(w\) are bijective with starting residues mod \(2^w\). Thus the selector retains every compatible fixed-gap pair of finite parity words beginning with an odd step, now at quasilinear rather than quadratic width. In particular the gap \(2^w\) allows any prescribed shared \(w\)-step word starting odd, followed by different parity. No claim is made about infinite itineraries, exact absolute placement, or the Collatz conjecture.

## Fixed odd modulus: preserve a ternary inverse address

The copy construction for the CRT-preserving extension works with a *whole packed block*, not only one two-point gadget at a time. For a fixed odd \(B>1\), start from any existing tail and append \(B\) copies of the selector block above its bits. Their start positions have the same residue modulo \(\operatorname{ord}_B(2)\); make all between-copy distances and old-to-new distances at least \(w+1\). Modulo \(B\) the added bit sum, internal energies and old-to-new cross energies repeat \(B\) times. The between-copy cross contribution is the same for every ordered-in-position pair of copies, and its multiplicity \(\binom B2\) is divisible by \(B\). Hence neither \(M\) nor \(g(M)\) changes mod \(B\). Modulo \(2^w\) the cross terms vanish and the change in \(L\) is \(-b_N B C\); both coefficients are odd, so this overwrites any desired odd anchor residue. For fixed \(B\), the added length remains \(O_B(w\log(w+1))\). The case \(B=1\) needs only one copy.

The replay checks the exact energy sum and the packed congruence independently for every even target at widths 1 through 16.

~~~js
function blocks(c){
 if(c===0n)return [];
 const s=c.toString(2), w=s.length;
 if(w<=3){
  const out=[];
  for(let j=1;j<w;j++)if(c>>BigInt(j)&1n)out.push([0,j+1]);
  return out;
 }
 const b=Math.ceil(w/2), B=1n<<BigInt(b), q=c/B-1n;
 const F=[0];
 for(let j=0;j<b;j++)if(q>>BigInt(j)&1n)F.push(b+1+j);
 const d=c-energy(F);
 if(d<0n||d>=2n*B||(d&1n))throw Error("carry");
 return [...(F.length>1?[F]:[]),...blocks(d)];
}
function energy(pos,w){
 let e=0n;
 for(let j=0;j<pos.length;j++)for(let i=0;i<j;i++){
  const d=pos[j]-pos[i];
  if(w!==undefined&&d>w)continue;
  e+=(1n<<BigInt(d-1))+(d===1?1n:0n);
 }
 return e;
}
function packed(c,w){
 const out=[];let offset=w;
 for(const F of blocks(c)){
  for(const i of F)out.push(offset+i);
  offset+=F.at(-1)+w+1;
 }
 return out.length?out:[w];
}
for(let w=1;w<=16;w++){
 const B=1n<<BigInt(w);
 for(let c=0n;c<B;c+=2n){
  if(blocks(c).reduce((s,F)=>s+energy(F),0n)!==c)throw Error("exact "+c);
  if(energy(packed(c,w),w)%B!==c)throw Error("mod "+[c,w]);
 }
}
console.log("All 65535 even residue targets through width 16 passed.");
~~~
