# Two ternary terminal reads; sharp row 128 through ten million

Fix a leading prime prefix, hold every input except its terminal label fixed, and allow any integer as the replacement. Let row zero be the input and let $z_j$ be the moving rightmost entry; the fixed driver $a_j$ is the preceding prefix's rightmost entry in row $j$. Thus $z_{j+1}=|z_j-a_j|$.

For every prime endpoint $13\le p\le10^7$ (664,574 endpoints), **two adjacent mod-3 reads suffice to force exact agreement at the second read**. Their positions may depend on the true prefix but not on the replacement. The second read is at latest row 128; no system reading residues strictly before row 128 can work uniformly in this range, even with more reads and larger moduli. Through 139,999 the corresponding census is 13,005 endpoints and sharp row 61. This sharpens [full mod-3 reads](https://github.com/eliottcassidy2000/math/blob/47738db87a64f33191a3d44e4067a16821bdb0c3/research/heraclitus-gilbreath-two-sided-terminal-alias-first-fold-reflection.md) and the [precision-independent 61-row fence](https://github.com/eliottcassidy2000/abstract-structures/blob/9927d1a853177cb3afd25226072066eeebd22100/abstract-concepts/gilbreath-precision-independent-leading-diagonal-61-row-fence.md). The contrast with a [bank which preserves the full observer's state](https://github.com/eliottcassidy2000/abstract-structures/blob/29236baef02758fb05249612cfa47cb5561dfdc3/abstract-concepts/gilbreath-terminal-alias-sparse-mod8-read-bank.md) is that the present test deliberately throws away the entire earlier ledger.

## Two local reads and no stored history

At the selected gate the true input is $a-v$, where $v\in\{1,2\}$ and $a<v+3$. The first read tests $z'_j\equiv a-v\pmod3$ and the second tests $z'_{j+1}\equiv v\pmod3$. The positive branch would give $z'_{j+1}\equiv-v$, impossible. On the other branch the output is in $[0,a]$, because $j\ge1$ and hence $z'_j\ge0$. The only value in this interval congruent to $v$ is $v$. Folding subsequently preserves equality. The two observations may even just report whether each residue equals the expected one.

More generally, if the true input is $a-v\ge0$, $v>0$ and $2v\not\equiv0\pmod M$, the two observations modulo $M$ force the exact output set $[0,a]\cap(v+M\mathbb Z)$. Every member is attainable: before the two observations, each preceding absolute-difference map has a nonnegative right inverse $y\mapsto a_j+y$. This is the one-gate instance of [residue-tree precision](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md), with the marked negative branch forced by incompatible positive-tail residues. It gives a finite sufficient cover to look for at larger endpoints: a negative gate with output 1 or 2 and driver less than output plus 3 on the right edge. It does not assert that one always exists.

## Optimality

A single residue read at any row is insufficient. Given its modulus, choose a sufficiently large integer of the read residue at that row and realize it by taking positive preimages up to the input. It stays arbitrarily large through all remaining folds. This also works if the single read is of the original input itself. Modulus 3 is minimal: modulo 2, absolute differences equal signed subtraction, so replacing the terminal by any integer of the same parity preserves the entire parity tape. On the large positive tail the apex is unbounded even within that parity class. This identifies exactly what the Rule 90 parity layer misses: the sign of the fold.

At endpoint 3,826,157 the first strictly negative comparison is into row 128; at 40,693 it is into row 61. Before each first negative comparison the genuine path, including ties, simply subtracts drivers. Replacing the last label by $p+L$ with $L>0$ a common multiple of the finitely many read moduli adds exactly $L$ at all earlier rows. It can make the final apex arbitrarily large. The argument also rules out an adaptive early reader: along the true transcript choose a common multiple of the moduli it actually queries.

## Exact replay

Sieve and retain only the first 128 cells of each right diagonal. The cutoff does **not** compute the true leading apex for all these endpoints: the extended result forces *equality* with that apex, not that it is 1, and does not apply to changing interior labels.

```js
const K=10000000,H=128,S=new Uint8Array(K+1).fill(1);
S[0]=S[1]=0;
for(let p=2;p*p<=K;p++)if(S[p])for(let t=p*p;t<=K;t+=p)S[t]=0;
let D=new Int32Array(H+1),N=D.slice(),i=1,count=0,max=0,early=0;
D[0]=2;
for(let p=3;p<=K;p+=2)if(S[p]){
  const n=Math.min(i,H); N[0]=p;
  let hit=0,firstNegative=0;
  for(let j=0;j<n;j++){
    const a=D[j],x=N[j];
    N[j+1]=Math.abs(x-a);
    if(!firstNegative&&x<a)firstNegative=j+1;
    const v=a-x;
    if(!hit&&j>=1&&(v===1||v===2)&&a<v+3)hit=j+1;
  }
  if(p>=13){
    if(!hit)throw Error("no two-read gate at "+p);
    count++; max=Math.max(max,hit);
    if(p<=139999)early=Math.max(early,hit);
    if(p===139999&&count!==13005)throw Error(count);
    if(p===40693&&firstNegative!==61)throw Error(firstNegative);
    if(p===3826157&&firstNegative!==128)throw Error(firstNegative);
  }
  [D,N]=[N,D];i++;
}
if(count!==664574||max!==128||early!==61)throw Error([count,max,early]);
```

## Extension to fifty million

The same two-read claim holds at all **3,001,129** prime endpoints from 13 through 50,000,000. Row **165** is necessary and sufficient uniformly: at 17,051,887 the first strictly negative comparison is into row 165, and it is itself a reset. Thus the [full-residue coalescence bound](https://github.com/eliottcassidy2000/math/blob/26e377aea35481d2de3387dca5599a83c7a56a78/research/littlewood-gilbreath-mod3-terminal-coalescence-through-fifty-million.md) can be achieved with both minimum precision and two physical reads. In the replay set `K=50000000,H=165`, change the expected final count and maximum to 3001129 and 165, and test `firstNegative===165` at 17051887. This still tests terminal identifiability, not the value of the original apex. It is not an implication of full-residue coalescence for general tapes: the [two-fold 8,6 example](https://github.com/eliottcassidy2000/abstract-structures/blob/150684e3b9f6d9927d45962c4e0da9cb4108b8b6/abstract-concepts/ternary-fold-two-read-reset-versus-three-read-ledger.md) provably needs all three of its reads.
