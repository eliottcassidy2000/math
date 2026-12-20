# One-sided dyadic wall tomography for finite parity edits

[Lagrange's dyadic-offset law](https://github.com/eliottcassidy2000/math/blob/56d51830d00dac0be7a8194e1b639e579890194f/research/lagrange-gilbreath-dyadic-offset-parity-defect-law.md) counts all changed cells before clipping. After clipping to the first cell of the one-sided adjacent-difference array, one fixed offset can miss an edit. **A bank of consecutive offsets loses no finite binary information.**

Let p_i be a binary edit supported at fixed indices 0,...,D-1 of a half-gap parity row, and let w_s(N) be the XOR it creates in the leftmost cell at depth N-s, with N a power of two. For N-s>=D-1, put t=s-1. Then
```
w_s(N) = sum_i p_i * binom(t+i,i) mod 2
       = xor_{i & t = 0} p_i.
```
Consequently the first m offsets have rank min(m,D), and D first-cell reads are necessary and sufficient to recover an arbitrary D-bit edit. If L is a power of two, a full L-offset period exactly recovers the XOR of the p_i in each residue class modulo L, for any finite support and a sufficiently late rung. The stable offset sequence for a nonzero edit has least period the smallest power of two strictly larger than its last nonzero index. Thus one can distinguish any two finite parity edits by changing the dyadic offset, even though either may be invisible at a particular offset.

## Proof

At every adjacent absolute-difference step, reduction mod 2 replaces subtraction with addition. The physical leftmost output therefore multiplies p_i by binom(N-s,i). As formal series mod 2, (1+x)^(N-s)=(1+x^N)(1+x)^(-s). For i<N the coefficient is binom(s+i-1,i) mod 2; Lucas's criterion is precisely absence of a binary carry in t+i. This argument respects one-sided clipping rather than reading an unphysical cell of the polynomial product.

For rank, take the first r=min(m,D) rows and columns. The Pascal identity binom(t+i,i)=sum_j binom(t,j)binom(i,j) factors that square as B B^T, with B unit lower triangular. It is invertible mod 2. No fewer than D binary observations can distinguish 2^D possible edits, even adaptively in the worst case.

For a full L-offset period write q_j as the parity of all edits with i≡j mod L. If v=L-1-t, the report is the subset sum of q_j over j⊆v (binary subset inclusion). The inverse is the same subset transform over F_2. For the period claim let P be the smallest power of two above the last support index. The offset sequence has period P by Lucas. If P>1, compare the two halves of the period. Their XOR is the subset transform of the upper-half block of p, with complemented index. Since that block is nonzero, the halves are not equal. A proper period of a sequence with period P would imply a period dividing P/2, impossible.

These are statements about the binary edit to the half-gap tape; they do not determine integer gaps, prove that an edited tape consists of consecutive primes, or prove Gilbreath. The odd prime-2 boundary is not being equated with the even half-gap tape.

## Archive transfers

- [Rule 90 on marked Zeckendorf chambers](https://github.com/eliottcassidy2000/math/blob/8c8915f0b7161ed461fbd92eb755989b7b7367ec/research/hardy-zeckendorf-rule90-marked-chambers-fourth-power-sieve.md): the binary address is part of a measurement. Varying the offset here runs through complemented addresses and recovers every class.
- [Collatz frieze minors](https://github.com/eliottcassidy2000/math/blob/f0b6e24d1f82a38b04b1bf2391e37aaa1e1a79/01-canon/theorems/THM-4604-collatz-words-are-the-reducible-locus-carries-are-the-extension-cocycle-and-traces-only-hear-the-tuning.md): one observation family can forget an extension register while another carries it. The dyadic wall family is invertible only for the stated binary register, not for the lost integers.
- [Chan–Pak cube contraction](https://github.com/eliottcassidy2000/math/blob/8bfa4ef372426a2b87c81acc5673ee1cb80bdd7e/05-knowledge/results/chanpak_moonshine_prime_blocks_20261118/cube_transfer.py): keep which coordinates coalesce under a projection. Here the exact aliasing classes under L offsets are the index residues mod L, not weight classes.

## Exact replay

```js
for(let p=1;p<1024;p++)for(const L of [1,2,4,8,16]){
 const N=32, initial=Array.from({length:N+1},(_,i)=>i<10?p>>i&1:0), d=[];
 let row=initial;
 for(let k=0;k<=N;k++){d.push(row[0]);row=row.slice(0,-1).map((x,i)=>x^row[i+1]);}
 let y=[];
 for(let t=0;t<L;t++){
  let b=0;for(let i=0;i<10;i++)if(!(i&t))b^=initial[i];
  if(d[N-1-t]!==b)throw Error("wall formula");
  y[L-1-t]=b;
 }
 for(let i=0;i<L;i++){
  let b=0,z=0;for(let j=0;j<L;j++)if((j&i)===j)b^=y[j];
  for(let j=i;j<10;j+=L)z^=initial[j];
  if(b!==z)throw Error("inverse");
 }
 if(L===16){
  let min=L;for(let h=1;h<=L;h*=2)if(y.every((b,j)=>b===y[(j+h)%L])){min=h;break;}
  if(min!==2**Math.ceil(Math.log2(p.toString(2).length)))throw Error("period");
 }
}
```
