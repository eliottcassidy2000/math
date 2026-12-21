# Two-shore integer Gilbreath array becomes exact binary at depth three

This strengthens [Weil's literal-run and cyclic preimage law](https://github.com/eliottcassidy2000/math/blob/fc7244ef482d990135df7d1a2593d13e237f9638/research/weil-gilbreath-two-shore-literal-runs-all-depths.md) and [Cauchy's all-depth positive carrier](https://github.com/eliottcassidy2000/math/blob/d6f00a2456c5a3510bbec5ce549c1d0fabcae6bb/research/cauchy-gilbreath-two-shore-positive-runs-at-every-depth.md). The 0-versus-2c ambiguity is confined to depth two, not every subsequent row. On the two-residue affine carrier the exact integer array agrees with Pascal XOR from depth **three onward**.

Let raw half-offsets be x_i=Mi+c b_i, with b_i in {0,1}, M>c>0. Put s_i=b_i XOR b_(i+1) (an ordinary binary transition indicator). Row 1 is M+c(b_(i+1)−b_i). Row 2 is
z_2(i)/c=|b_(i+2)−2b_(i+1)+b_i|=s_i+s_(i+1).
The identity holds because two successive nonzero binary transitions have opposite signs. Therefore row 3 is
z_3(i)/c=|s_i+s_(i+1)−s_(i+1)−s_(i+2)|=s_i XOR s_(i+2).
It follows by induction that all rows d>=3 have exactly binary palette {0,c}, and z_d/c=(1+E)^d b as an equality of literal bits, not only parity. This is an exact discrete cancellation of the shared middle edge. No analogous equality is asserted for arbitrary prime gaps.

## Complete ternary row-two language
A finite row of length L, divided by c, has possible symbols y_i∈{0,1,2}. It occurs iff s_i+s_(i+1)=y_i has a binary solution of length L+1. Between consecutive non-1 entries y_i,y_j (each 0 or2), the compatibility condition is
y_j/2 = (y_i/2) XOR ((j−i−1) mod 2).
A starting non-1 symbol pins both incident transition bits, and runs of ones flip the bit at each step, proving necessity and sufficiency. If every y_i=1 there are two alternating s words; otherwise a feasible y has exactly one s word. Each s has exactly two raw b lifts by the initial bit. Thus there are precisely 2^(L+1)−1 distinct ternary row-two words: all ones has four raw preimages, every other feasible word has two. In particular two adjacent 0,2 (or 2,0) are forbidden. This is the one hidden carry at depth two: summation rather than XOR preserves one extra magnitude.

## Literal arbitrary binary rows and simultaneous rows
At every d>=3 any prescribed row in {0,c}^L has exactly 2^d raw binary preimages of length L+d: the upper-triangular Pascal solve with d initial free bits. This corrects the weaker parity-only statement. A collection of prescribed later cells at variable depths is feasible precisely when the corresponding F2 equations in the raw bits are consistent. If the equations have rank r on N raw bits, exactly 2^(N−r) raw tapes realize all the literal integer constraints, not just residue constraints. In particular one can demand arbitrary *zeros and ones together* on a single row and predict every later cell; all magnitudes are fixed on that carrier.

In a cyclic displayed period P, put v=2^nu2(P). The exact binary target y at d>=3 is attainable iff its polynomial is divisible by (x+1)^min(v,d) in F2[x]/(x^P−1). Every attainable target has 2^min(v,d) raw preimages. This is the whole cyclic image, including mixed zero/positive patterns, not only an all-positive run.

## Prime realization and scope
Use the precise guarded tuple construction of Weil cited above: enlarge M to a multiple of all odd primes <=N and greater than c; the N retained offsets occupy only two residue shores, and assign independent large guard primes to missed positions. Dickson would imply actual consecutive-prime blocks for every such prescribed finite stencil. Thus conditional on Dickson, every finite binary shape of literal heights 0,c and any depth d>=3 occurs on actual consecutive primes; this includes exact zero/positive boundaries and is stronger than arbitrary parity-only data. No estimate on root size or uniform leading-wall conclusion follows.

## Independent finite replay
```js
for(let n=4;n<=16;n++){
 let seen=new Map();
 for(let x=0;x<2**n;x++){
  let b=Array.from({length:n},(_,i)=>x>>i&1);
  let g=b.slice(1).map((v,i)=>3+v-b[i]);
  let y=g.slice(1).map((v,i)=>Math.abs(v-g[i]));
  let k=y.join("");seen.set(k,(seen.get(k)||0)+1);
  let z=y.slice(1).map((v,i)=>Math.abs(v-y[i]));
  for(let i=0;i<z.length;i++)if(z[i]!==((b[i]^b[i+1]^b[i+2]^b[i+3])))throw Error("literal");
 }
 if(seen.size!==2**(n-1)-1||[...seen].some(([k,v])=>v!==(k==="1".repeat(n-2)?4:2)))throw Error("language");
}
```
The connection to [Lagrange's two-center integer cut](https://github.com/eliottcassidy2000/math/blob/91f00ae976fa72eb69f52326767d41d34a581f78/research/lagrange-gilbreath-two-centers-depth-two-smith-splice.md) is precise: here the binary carrier has designed away the extra magnitude rank after one further fold. The sum on consecutive transitions is a two-source marked overlap, and its cancellation is the same phenomenon as a retained boundary register eliminating an internal tensor coordinate. In Ferrers language the row-two height-two marker never touches a height-zero marker, so the next absolute fold cannot retain a height-two term. This is a genuine literal-integer result on the carrier, not a global proof of Gilbreath.
