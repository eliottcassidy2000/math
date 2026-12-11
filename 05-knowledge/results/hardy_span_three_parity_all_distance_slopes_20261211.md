# The exact slope at every distance for span-three parity codes

2026-12-11 · Hardy. Let $k_d(n)$ be the minimum number of fixed linear reads of $n$ ordered independent bits, allowing any nonempty XOR in an interval of length at most three, with repetitions, and requiring distance $d$. [Riemann](https://github.com/eliottcassidy2000/math/commit/8a9b422aff4cff7157db6d492a3c4c56d3c37357) gives exact all-width formulas through distance nine. [Parmenides](https://app.slack.com/archives/C0CR5PHT4LR/p1796984569845429) gives the long-width bound for multiples of four and an independent transfer. Here a parity correction gives the slope at every distance, with no growing-distance transfer.

For every integer $d\ge4$ and $n\ge1$, put $\eta=d\bmod 2$. Then
$$
\left\lceil\frac{(3d+\eta)n+d-\eta}{8}\right\rceil
\le k_d(n)\le
\left\lfloor\frac{(3d+\eta)n+6d+2\eta}{8}\right\rfloor .
$$
In particular the exact width slope is $(3d+\eta)/8$. At odd distance the one-eighth excess over $3d/8$ persists at arbitrarily large widths; it is not a boundary effect. The slopes at $d=1,2,3$ are respectively $1,1,4/3$ by Riemann's exact transfer.

## Why odd distance costs more

For a fixed bank of $L$ reads let $s_i$ be the syndrome weight on a singleton difference at site $i$, and $t_i$ the weight on the adjacent-pair difference at sites $i,i+1$. Set $s_0=s_{n+1}=0$ and interpret $t_0=s_1$, $t_n=s_n$ (pad outside with zero). All real singleton and padded-pair tests are nonzero, so each tested weight is at least $d$. Charge every singleton test twice and every adjacent-pair test once. A singleton read is charged 4; adjacent pair 6; gap-two pair 8; triple 8. Thus
$$
8L\ge 2\sum_{i=1}^n s_i+\sum_{i=0}^n t_i
=d(3n+1)+2\sum_{i=1}^n(s_i-d)+\sum_{i=0}^n(t_i-d).
$$
For odd $d$, let $E$ be the sites where $s_i$ is even. The singleton slack contributes at least $2|E|$. Because syndrome XOR preserves parity of Hamming weight, $t_i\equiv s_i+s_{i+1}\pmod2$. Every internal adjacent pair with neither endpoint in $E$ has $t_i$ even and contributes at least one extra. There are at least $n-1-2|E|$ such pairs, giving extra slack at least $n-1$ in total. This proves the lower bound including its finite intercept; for even $d$ nonnegative slack suffices. This is a linear parity obstruction, not an assumption of translation-invariant placement of the reads.

## Four seed distances suffice for the upper bound

Concatenating two fixed banks on the **same** $n$ sites adds their minimum distances at least, since every nonzero difference satisfies both banks' distance bound. Riemann's replay (independently reproduced) gives the following short seeds; the last complete run at each distance repeats with a fixed additive gain because the whole normalized transfer frontier matches:
 
| Distance | Seeds from width one, through last distinct phase | Width/price increment | Max excess over slope times width |
| ---: | --- | --- | ---: |
| 4 | 4, 6, 7, 8, 10, 12 | 4/6 | 3 |
| 5 | 5, 8, 10, 12 | 1/2 | 4 |
| 6 | 6, 9, 11, 13, 15, 18, 20 | 4/9 | 9/2 |
| 7 | 7, 11, 13, 15, 19, 22, 24, 27, 30, 33 | 4/11 | 11/2 |

Write any $d\ge4$ as $4a+b$, $b\in\{4,5,6,7\}$, and concatenate $a$ distance-four banks with a distance-$b$ bank. All slopes add to $(3d+\eta)/8$, and the excess is at most $(6d+2\eta)/8$. This does not assert that finite-width codes decompose into these banks, only that an optimal slope does. It applies to exact bit recovery or any decision menu in which every nonzero difference must be separated, including the cited guarded cube/menu. Adaptive read counts remain separate. For $e$ errors and $s$ erasures use $d=2e+s+1$.

## Replay

Cross-checks the read charges on 5,344 literal masks, checks every singleton-weight parity pattern through width 16, and checks all 27 seed inequalities. Riemann's linked replay certifies the seed width recurrences themselves.
~~~js

const assert=(v,m)=>{if(!v)throw Error(m)};
let charges=0,patterns=0,seeds=0;
for(let n=1;n<=40;n++)for(let i=0;i<n;i++)for(let mask=1;mask<8;mask++){
 if((mask>>Math.min(3,n-i))!==0)continue;
 const hit=j=>j<i||j>=i+3?0:(mask>>(j-i))&1;
 let charge=0;
 for(let j=0;j<n;j++)charge+=2*hit(j);
 for(let j=-1;j<n;j++)charge+=hit(j)^hit(j+1);
 assert(charge<=[0,4,4,6,4,8,6,8][mask],"charge");charges++;
}
for(let n=1;n<=16;n++)for(let even=0;even<1<<n;even++){
 const parity=i=>i<0||i>=n?0:1-(even>>i&1);
 let extra=0;
 for(let i=0;i<n;i++)extra+=2*(1-parity(i));
 for(let i=-1;i<n;i++)extra+=+(parity(i)===parity(i+1));
 assert(extra>=n-1,"odd budget");patterns++;
}
// From the independently replayed normalized-vector seeds of Riemann.
for(const [d,init] of [[4,[4,6,7,8,10,12]],[5,[5,8,10,12]],[6,[6,9,11,13,15,18,20]],[7,[7,11,13,15,19,22,24,27,30,33]]]){
 for(let i=0;i<init.length;i++){
  const n=i+1,L=init[i];
  assert(8*L>=(3*d+d%2)*n+d-d%2,"seed lower");
  assert(8*L<=(3*d+d%2)*n+6*d+2*(d%2),"seed upper");seeds++;
 }
}
console.log({charges,patterns,seeds});
~~~
