# First-spill fresh rivals: the exact 53-step opening and its ternary carry

**Proved:** inverse progression compiler and nesting across depths. **Finite-exact with replay:** shortest first-spill rivals for k=10–19, and a sharp bound uniform for all k>=10. No claim about a different meeting, or universal descent.

Use the positive shortcut map T. For x=8^k m−5, m>0 and m=1 mod 8, the parity word is (OOE)^k followed by exactly two E's. The first spill y=(9^k m−5)/2 follows the first of those E's. The parent's forward edge into y is even; a fresh rival is any strictly smaller positive seed reaching y by an odd incoming edge. The comparison is against x, not the apex. See the [earlier signed ascent and cooling analysis](littlewood-collatz-ternary-first-hit-and-signed-ooe-joins.md).

## Exact shortest lengths

| k | Smallest possible shortcut length over the whole m class | States visited at the excluded cap one smaller | One successful m |
|--:|--:|--:|--:|
| 10 | 53 | 4,475 | 37885225 |
| 11 | 59 | 10,043 | 126882761 |
| 12 | 65 | 22,522 | 2493102409 |
| 13 | 68 | 33,779 | 1196600217 |
| 14 | 73 | 75,871 | 8473375785 |
| 15 | 76 | 113,969 | 7364878849 |
| 16 | 79 | 171,098 | 9274199257 |
| 17 | 85 | 385,034 | 20165621041 |
| 18 | 91 | 866,102 | 191170636249 |
| 19 | 94 | 1,299,425 | 595122789761 |

For k=10, **exactly one progression** succeeds at length 53:
`m = 37,885,225 mod 38,263,752`, with 38,263,752=8·3^14. At its first m the seed is 40,678,950,594,150,395; the smaller rival is 35,672,379,476,606,975. The backwards word beginning at y is
`OEEEEEOEEOOEOEEOEOEEOOEOEEOOOEEOOOOOEOOOOOOOOOOOOOOOO`.
This is a 53-step rival, not a time for the original arm to drop. Exhaustive progression counts at the shortest lengths for k=10..15 are 1,3,3,2,5,2 respectively; distinct here means distinct successful inverse words (their progressions in each row are disjoint).

The lower bound **53 holds for every k>=10**, not merely the table. If l>=k and the l-family has a smaller fresh rival at m, take m'=9^(l−k)m in the k-family. It gives the very same spill, the same even incoming edge there, and the k-seed 8^k 9^(l−k)m−5 is no smaller than the l-seed. Also m'=1 mod 8. Hence the minimum cannot decrease with k. This threshold concerns only the tagged first spill.

## Compiler and the aliquot comparison

The first backward move must be odd, giving (2y−1)/3=3^(2k−1)m−2. Record a reverse node as `(current=u+v t, original parameter m=a+b t, t>=0)`. Inverse E doubles the current coordinate, preserving the guard. Inverse O is `(2z−1)/3`: if v is 0 mod 3, either the whole progression passes or it all fails. Otherwise only one residue t=j mod 3 is legal; substitute t=j+3s, and only then divide. These are exact affine preimages, not residue-only guesses, and the two original coordinates must travel together. Positivity follows from y>0 and the positive legal preimages. The comparison u+v t<8^k(a+b t)−5 is decided by its intercept and slope. With R moves left, inverse moves multiply z+1 by at least 2/3, so if both coefficients of `2^R(z+1)−3^R(x+1)` are nonnegative, the whole branch can be discarded. The replay checks both before stopping.

The [Lehmer-five note](../05-knowledge/results/collatz_aliquot_lehmer_five_20260927.md) and [guarded aliquot compiler](../05-knowledge/results/aliquot_guarded_cycles_20261014e.md) distinguish a driver retained by divisor algebra from a congruence consumed by a branch. This first spill makes the difference literal: the negative shadow is −2 after the first inverse O. Its perturbation starts at 3^(2k−1)m. Every further inverse O spends one ternary digit, while inverse E does not spend it. The first unresolved digit can be handled by refining the parameter, not guessing a new shadow. At every excluded cap in the table, the comparison prune actually stops all branches before any parameter split is required. The [39–40–41 aliquot hinge](../05-knowledge/results/collatz_39_40_41_aliquot_hinge_20261208/README.md) has the matching ternary power packet, but the aliquot guard is about real marked factors, not just an affine residue.

### Replay

```js
const run=(k,L)=>{
  const D=Array.from({length:L+1},(_,i)=>3n**BigInt(i)), E=Array.from({length:L+1},(_,i)=>2n**BigInt(i));
  const p=8n**BigInt(k), q=3n**BigInt(2*k-1);
  let nodes=0,prunes=0, split=0;
  function f(t,u,v,a,b,w){
    nodes++;
    const x=p*a-5n, X=p*b, delta=u-x, drift=v-X;
    if(delta<0n||drift<0n){const s=delta<0n?0n:delta/(-drift)+1n;return {k,t,m:String(a+b*s),x:String(x+X*s),rival:String(u+v*s),w}}
    if(t===L)return null;
    const R=L-t;
    if((u+1n)*E[R]>=(x+1n)*D[R] && v*E[R]>=X*D[R]){prunes++;return null;}
    if(v%3n===0n){
      if((2n*u-1n)%3n===0n){const y=f(t+1,(2n*u-1n)/3n,2n*v/3n,a,b,w+"O");if(y)return y}
    }else{
      split++;let j=0n;while((2n*(u+v*j)-1n)%3n!==0n)j++;
      const y=f(t+1,(2n*(u+v*j)-1n)/3n,2n*v,a+b*j,b*3n,w+"O");if(y)return y;
    }
    return f(t+1,2n*u,2n*v,a,b,w+"E");
  }
  return {k,L,result:f(1,q-2n,8n*q,1n,8n,"O"),nodes,prunes,split};
};
const rows=[53,59,65,68,73,76,79,85,91,94];
for(let i=0;i<rows.length;i++){
  const k=10+i, l=rows[i];
  const bad=run(k,l-1), hit=run(k,l).result;
  if(bad.result||!hit||hit.t!==l)throw Error(k);
  let a=BigInt(hit.x), b=BigInt(hit.rival), prev=0n;
  const T=x=>x%2n?(3n*x+1n)/2n:x/2n;
  for(let j=0;j<3*k+1;j++)a=T(a);
  for(let j=0;j<l;j++){prev=b;b=T(b);}
  if(a!==b||prev%2n!==1n||BigInt(hit.rival)>=BigInt(hit.x))
    throw Error("trajectory "+k);
  console.log(k,l,bad.nodes,hit.m);
}
```
To list every minimum-length progression rather than stop at a witness, collect `(a+b*s,b)` at the comparison with the same first successful s and return null there. At a proven minimum no shorter hit can mask a length-l hit.

## The 19 seam and a square subfamily are genuinely independent of minimal time

Pair the k=10 ascending arm with the auxiliary ascent starting at 2x+5. Both complete k OOE blocks; the shifted heights are always in ratio 2. With table orders M=4x_i+1 and N=4(2x_i+5)+1, one has N=2M+19 at the aligned rows. Also M_i+19=4·8^(k−i)9^i m. Thus the common order is 19 iff m=0 mod 19, otherwise 1, and the sizes multiply by 13 mod 19 between blocks (13 has order 18). This concerns the auxiliary arm, not the first-spill rival's own orbit.

The optimal length-53 progression has period 8·3^14 coprime to 19, so exactly one nineteenth of it has the full seam. The smallest such parameter is 305,731,489. The common layers are exactly the strips starting at j·lcm(M,N) with 0<=j<=9 when M>=209 and 19 divides M: the largest product in the common square is (M−1)^2, and the row a=M−1 steps by at most the strip width M, so it visits all ten strips. Without the seam there is only the unwrapped strip. Neither branch changes the optimal inverse length.

There is even a square-compatible subfamily: take m=r², r=29,233,267 mod (19·8·3^14). The initial representative gives m=854,583,899,493,289, meets the optimal reverse progression and is divisible by 19. The shifted height on every alternate row is a literal square: x_i+5=2^(3(k−i))3^(2i)r², and for k−i even its square root multiplies by 9/8 every two blocks. This is a square arithmetic register on the ascent, not a square-sum Hamilton path claim. It exhibits a common overlap mark, a square-height mark, and the shortest legitimate join without treating any of them as a substitute for the other.
