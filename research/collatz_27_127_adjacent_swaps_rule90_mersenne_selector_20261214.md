# Collatz 27 and 127: overlap hides the wall bit, not the endpoint

**Result.** Use the first 128 shortcut Collatz branch bits of seed 27 or 127. The allowed edit is to swap an adjacent EO/OE pair with at least three odd branches to its right, at disjoint positions. All edited words have a common Rule 90 wall bit at depth 127 and a common exact Collatz endpoint residue mod 27, while the endpoint can reach every residue mod 127. The sharp number of independent swaps in this model is **eight for the tape of 27 and seven for the tape of 127**. Every edited word is realized by a positive integer start in the *same* initial class modulo 27·127 as the named seed. It is not a claim about new trajectories from that very same integer seed, or about consecutive-prime gap tapes.

Archive sources: the [mod-27 nilpotent clock and the 27 orbit](https://github.com/eliottcassidy2000/math/blob/9c3a66ccddb72119c578f08814352c61564a7b60/05-knowledge/results/hadamard_collatz_27_frobenius_nilpotent_clock_20261212.md) already distinguish the modulus from the seed; the [paid source-127 archive](https://github.com/eliottcassidy2000/math/blob/e23957175f01094d0c5fe28e6767f4a9a3758c62/05-knowledge/results/collatz_paid_exit_127_20261012.md) concerns integer exits, not a residue selector. The [exact Gilbreath Rule 90 wall reduction](https://github.com/eliottcassidy2000/math/blob/83b78b28/research/gilbreath_rule90_constant_wall_runs_exact_strips_20261214.md) supplies the Pascal read, and the [paired sign-ratio atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/67271267ab7899cfc4f8a4006d546d9a9e9c6abd/abstract-concepts/paired-path-sign-ratios-for-square-probes.md) supplies the methodological distinction between compatible local edits and a joint physical instance. The earlier [27-period Rule 90 ring](https://github.com/eliottcassidy2000/math/blob/e23957175f01094d0c5fe28e6767f4a9a3758c62/research/rule90_inverse_shift_optimized_time27_108_20261213.md) is genuinely a third meaning of 27, not a period claim about Collatz.

## The exact overlap

Let S be the right shift on a one-sided tape and D=1+S over F₂. For a branch word ε and its first-wall read W_t=(D^t ε)_0, swapping indices j,j+1 toggles the two adjacent source masks. Hence the difference is
```
 ΔW_t = binom(t,j)+binom(t,j+1) = binom(t+1,j+1) mod 2.
```
This is a sum of two overlapping translated Pascal/Sierpiński triangles, with exact cancellation where both contribute. At t=127, all 128 binomial coefficients in row 127 are odd, and ΔW_127=0; equivalently the interior coefficients of row 128 are even. The entire binary history is not hidden: at t=126 a single adjacent swap changes the wall bit. The same binary operator governs Gilbreath because |u−v|≡u+v mod 2, but applying this operator to a Collatz branch word does not make it a prime-gap word.

## The odd endpoint still sees the edit

Use E(x)=x/2 and O(x)=(3x+1)/2 with the parity guards. For a length-n word with s odd branches, the exact numerator of T^n(x) over 2^n is
```
 3^s x + Σ_j 2^j ε_j 3^(number of odd branches strictly after j).
```
For a swap starting at j with t odd branches after the pair, its contribution to the numerator is ±2^j3^t (positive when OE is replaced by EO). Disjoint swaps preserve the odd count in each pair, so all these contributions add **exactly over the integers**. The slope is unchanged. The mod-27 contribution is zero for t≥3; mod 127 it is always a unit. Fix the starting class modulo 27·127. Any finite parity word determines exactly one 2-adic residue mod 2^n, so CRT supplies an actual positive starting integer with the chosen odd-modulus class. The resulting endpoint varies by a fixed invertible scaling of these charges modulo 127.

For comparison, if the individual parity bits are varied from the all-even word, the same numerator is the multilinear polynomial
```
 x ∏_i(1+2ε_i) + Σ_j 2^j ε_j ∏_{i>j}(1+2ε_i).
```
The coefficient at any nonempty marked set I is 2^(|I|−1)(2x+2^min I). Thus individual bit changes carry higher interactions, but the disjoint paired-swaps model cancels all mixed differences of order at least two. This is not a proof of the quoted third-order threshold for a signed Gilbreath layer bank: those are different gate variables and their interactions run along physical chains. In that bank the extreme-source obstruction survives any linear-span calculation. For every *one* signed board there is only one path from an extreme input, so its coefficient is a product of signs, always ±1. The Collatz calculation gives a second example of why allowed individual boards should not be replaced by the lattice spanned by their responses.

## Why seven swaps demand a signed doubling orbit

More generally, let p=2^r−1 be a Mersenne prime with r≥3 and let r unit charges have all p residues among their 2^r subset sums. There is one repeated residue z, all others have multiplicity one. At every nontrivial complex p-th root ζ this gives
```
 ∏_i (1+ζ^w_i) = ζ^z.
```
Take absolute values and replace 1+ζ^w by (1−ζ^(2w))/(1−ζ^w). The even exponents on pairs of nonzero classes ±a are the difference of their multiplicities before and after doubling, and sum to zero. [Franz's independence lemma](https://doi.org/10.1515/crll.1935.173.245) forces all differences to vanish: the even integer exponents have product one (pairing conjugates), so they are zero. Each doubling orbit on nonzero signed classes has length r, since 2^j≠±1 mod p for 0<j<r. The multiset must therefore contain exactly one such orbit. Conversely the r signed binary weights of one orbit give all p residues; changing the signs merely translates the set of subset sums. This is a genuine link from the arithmetic of the 127-clock to the seven binary layers, not just the equality 127=2^7−1.

At p=127, ord(2)=7 and ord(3)=126; 3^9=−2 mod 127. Thus the orbit of a swap is indexed by t mod 9, and its slot within that orbit by j+floor(t/9) mod 7. Select all seven slots without sharing a position. For the 27 tape only rails t≡2,7,8 mod 9 have all seven slots at all. Rail 2 forces adjacent swaps starting at 85 and 86; rail 7 forces 93 and 94. On rail 8 the slot with candidates 9 and 91 is blocked by the forced slots at 8 and 92. Hence no seven disjoint swaps. The 127 tape has a seven-swap solution on rail 3.

| Original tape | Swap start positions, zero based | Common endpoint mod 27 | Common depth-127 wall bit |
| --- | --- | ---: | ---: |
| 27 | 7, 40, 55, 80, 97, 102, 110, 119 | 1 | 0 |
| 127 | 6, 31, 49, 67, 85, 103, 121 | 2 | 0 |

The joint starting class, physical parity guards, all mod-127 outputs, the unchanged mod-27 output, and the wall bit are checked on all 384 edited words. The result neither bounds prime gaps nor settles parity or odd divisibility runs for actual primes.

## Exact replay

```js
const p=127;
const mod=(x,m=p)=>(x%m+m)%m;
const pow=(x,e,m=p)=>{let v=1;while(e--)v=mod(v*x,m);return v};
function itinerary(x,N) {let a=[];while(N--){a.push(x%2);x=x%2?(3*x+1)/2:x/2}return a}
function candidates(x,N){
 const a=itinerary(x,N),C=[];let s=a.reduce((a,b)=>a+b,0);
 for(let j=0;j<N-1;j++){s-=a[j];const t=s-a[j+1];if(a[j]+a[j+1]===1&&t>=3)C.push({j,t,w:mod(pow(2,j)*pow(3,t)*(a[j]?1:-1))});}return C;
}
const full=(1n<<127n)-1n;
const step=(S,d)=>S|((S<<BigInt(d)&full)|(S>>BigInt(127-d)));
function check7(C) {
 const F=Array.from({length:9},()=>Array.from({length:7},()=>[]));
 for(const o of C)F[o.t%9][(o.j+Math.floor(o.t/9))%7].push(o);
 for(const groups of F){
  function rec(i,sel){
   if(i===7)return sel;
   for(const x of groups[i])if(sel.every(y=>Math.abs(y.j-x.j)>1)){
    const a=rec(i+1,[...sel,x]);if(a)return a;
   }
   return null;
  }
  const a=rec(0,[]);if(a)return {a};
 }
 return {a:null};
}

const eg=(a,b)=>{if(!b)return [a,1n,0n];const [d,x,y]=eg(b,a%b);return [d,y,x-(a/b)*y]};
const M=(x,m)=>(x%m+m)%m;
function realize(a,c){
 const Q=1n<<BigInt(a.length), h=3429n, i3=M(eg(3n,Q)[1],Q);
 let v=1n,x=0n;
 for(let j=0;j<a.length;j++)if(a[j]){v=v*i3%Q;x=M(x-(v<<BigInt(j)),Q)}
 x+=Q*M((BigInt(c)-x)*eg(Q,h)[1],h);
 return x||Q*h;
}
function foldbit(a){a=a.slice();while(a.length>1)a=a.slice(1).map((x,i)=>x^a[i]);return a[0]}
for(const [x,J] of [[27,[7,40,55,80,97,102,110,119]],[127,[6,31,49,67,85,103,121]]]){
 const a=itinerary(x,128),C=candidates(x,128),D=J.map(j=>C.find(z=>z.j===j));
 if(D.some(z=>!z)||J.some((j,i)=>i&&j-J[i-1]<2))throw Error("swap positions");
 const s=check7(C);
 if(Boolean(s.a)!==(x===127))throw Error("seven criterion");
 const V=new Set(),T=new Set(),W=new Set();
 for(let m=0;m<1<<J.length;m++){
  const b=a.slice();for(let i=0;i<J.length;i++)if(m>>i&1){const j=J[i];[b[j],b[j+1]]=[b[j+1],b[j]]}
  let v=realize(b,x);
  if(v%3429n!==BigInt(x))throw Error("anchor");
  for(const e of b){if(v%2n!==BigInt(e))throw Error("parity guard");v=e?(3n*v+1n)/2n:v/2n}
  V.add(Number(v%127n));T.add(Number(v%27n));W.add(foldbit(b));
 }
 if(V.size!==127||T.size!==1||W.size!==1)throw Error("coverage");
 console.log({seed:x,candidates:C.length,minimum:J.length,weights:D.map(x=>x.w),end27:[...T],wall127:[...W]});
}

```
