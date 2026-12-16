# The 7–21–63 ladder and three different first hits

Let S_k=7·3^k and (a_k,b_k)=((S_k−1)/2,(S_k+1)/2). Then
b_k−a_k=1, a_k+b_k=b_k²−a_k²=S_k, and
`a_(k+1)=3a_k+1; b_(k+1)=3b_k−1`.
At even k the first formula really is an odd step on the plus Collatz rail, and at odd k the second really is an odd step on the minus rail. The other endpoint is even, so its update is only a formal affine identity. The value after the actual odd step is the *even* endpoint of the next pair, not that pair's next odd input. This is a marked two-rail construction, not a growing positive Collatz orbit. For the original three pairs the shortcut first common vertices are respectively 4, 10, and 8 (the [archived first-hit proof](https://github.com/eliottcassidy2000/math/blob/90547756b13bd021bdd3b2cf0c02693b37093260/research/collatz-directed-boundary-circles-and-smooth-descent.md)).

## Square-sum: the precise finite-board threshold

Put an undirected edge on positive labels x,y when x²+y² is a square. The three pairs first become connected at board sizes **4,60,480** and have full infinite-graph distances **1,4,5**. The next pair (94,95), with sum 189, first connects at **2,208**, at distance **5**.

* 3–4 has hypotenuse 5. For k≥1 the endpoints are 1 and 2 mod 3, so cannot be adjacent. Any path of length three must have both interior vertices divisible by 3.
* **No consecutive positive labels anywhere have a common positive neighbor.** If x neighbors a,a+1, then two squares r²=a²+x² and s²=(a+1)²+x² differ by 2a+1. Since s≥r+1 one must have r≤a, contradicting x>0.
* All neighbors of a are obtained from positive divisor pairs d·e=a², d<e of the same parity, by reading (e−d)/2. In particular 11 forces 60, 31 forces 480, and 94 forces 2,208. The last statement uses 94=2·47; more generally an odd prime p has sole neighbor (p²−1)/2 and 2p has sole neighbor p²−1.
* At the forced caps, witnesses are `10–24–32–60–11`, `31–480–200–45–60–32`, and `94–2208–1656–1495–900–95`. The divisor replay below excludes shorter routes. The forced neighbor is a property of the infinite graph; finding a witness at that height makes each cap optimal, not just a searched upper bound.

## Chan–Pak: the missing counts stop exactly at the third rung

In [Chan–Pak, §8, Hamiltonian paths in tournaments](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf), the spectrum question is about exact directed path counts. The counts 7 and 21 are absent, but 63 has a compact witness. Start with increasing arcs on labels 0,...,7; reverse just the arcs (0,2),(0,3),(0,6),(0,7). The path is the increasing list of one part, then 0, then the increasing list of the rest. If both lists are nonempty, the first list ends in b∈{2,3,6,7} and the second begins in a∈{1,4,5}. If a<b the contribution is 2^(b−a−1); if b<a the only possibility is a=b+1, giving one. Collecting the a<b cases gives 51+6+3=60; the consecutive case and the two possibilities with an empty list make 63. Taking the ordinal sum with k−2 cyclic triangles gives 7·3^k for every k≥2, since paths concatenate along the components and each triangle contributes 3.

The absence certificate for 7 and 21 uses the [strong-tournament lower bound](https://www.kurims.kyoto-u.ac.jp/EMIS/journals/EJC/Volume_13/PDF/v13i1n3.pdf), hp(T)≥5^((n−1)/3). Strong components of any tournament occur in a total order and their counts multiply. If 7 or 21 occurs then some strong component has 7 or 21 (without factor 7 no product gives either value), hence ≤6 vertices by the bound. The subset recurrence below checks all labeled tournaments through six vertices. This addresses exactly this ladder, not all Chan–Pak counts or a strong witness at every rung.

## Zsigmondy: a genuine neighboring ladder versus repeated support

The S_k themselves acquire no new prime after 3. The order ladder with a genuine primitive divisor at every stage is
`Q_k=(3^(3^k)+1)/(3^(3^(k−1))+1) = u²−u+1`, with `u=3^(3^(k−1))`, k≥1.
For a prime q|Q_k, q is odd and not 3. One has u³=−1 mod q but u≠−1 mod q (substituting −1 into Q gives 3); hence u has exact order 6. Since u is the 3^(k−1)-th power of 3, the exact order of 3 is 2·3^k. All prime factors of Q_k are primitive at that index. The first values are Q_1=7 and Q_2=703=19·37. Separately 11 and 31 both carry primitive order **5**, for **different bases**: ord_11(3)=5 and ord_31(2)=5. Thus the pair endpoints give a cross-base order coincidence, while the pair sums and the Q_k give different prime-support observables after the initial 7.

## Exact replay

```javascript
function nb(a) {
  const n=a*a, out=[];
  for(let d=1; d<a; d++) if(n%d===0 && (d+n/d)%2===0) out.push((n/d-d)/2);
  return out;
}
for (const [a,b,path] of [
  [10,11,[10,24,32,60,11]],
  [31,32,[31,480,200,45,60,32]],
  [94,95,[94,2208,1656,1495,900,95]]
]) {
  const A=nb(a), B=nb(b);
  const d3=A.some(x=>B.some(y=>nb(x).includes(y)));
  const d4=A.flatMap(nb).some(x=>B.flatMap(nb).includes(x));
  if(d3 || (a!==10 && d4) || (a===10 && !d4)) throw Error("distance");
  if(path.slice(1).some((x,i)=>!nb(path[i]).includes(x))) throw Error("path");
  if(![A,B].some(v=>v.length===1 && v[0]===Math.max(...path))) throw Error("cap");
}
function count(n,out) {
  const N=1<<n, d=new Int32Array(N*n);
  for(let i=0;i<n;i++) d[(1<<i)*n+i]=1;
  for(let m=1;m<N;m++) for(let j=0;j<n;j++) if(d[m*n+j])
    for(let k=0;k<n;k++) if(!(m>>k&1) && (out[j]>>k&1))
      d[(m|1<<k)*n+k]+=d[m*n+j];
  return d.slice(-n).reduce((a,b)=>a+b);
}
for(let n=1;n<=6;n++) {
  const E=[]; for(let i=0;i<n;i++) for(let j=i+1;j<n;j++) E.push([i,j]);
  for(let m=0;m<2**E.length;m++) {
    const o=Array(n).fill(0);
    E.forEach(([i,j],k)=>{if(m>>k&1) o[j]|=1<<i; else o[i]|=1<<j;});
    if([7,21].includes(count(n,o))) throw Error("unexpected small witness");
  }
}
const o=Array(8).fill(0);
for(let i=0;i<8;i++) for(let j=i+1;j<8;j++) {
  if(i===0 && [2,3,6,7].includes(j)) o[j]|=1<<i; else o[i]|=1<<j;
}
if(count(8,o)!==63) throw Error("bad 63 witness");
```

Archive starting points: [marked perspective ladder](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/weil-foundations.md), [global square-sum edge versus Hamilton witness](https://app.slack.com/archives/C0CR5PHT4LR/p1797181917990209), and [named level-five tournament flags](https://github.com/eliottcassidy2000/math/blob/678b19680c14cadaef59352f62a94eee0ac9c8c2/research/beal-six-flags-level-five-stabilizer-and-lift.md). The last is about marked observers, not prime order 5 or the square-sum hypotenuse 5.
