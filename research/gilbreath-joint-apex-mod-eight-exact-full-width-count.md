# Full-width joint Pascal pooling modulo eight costs exactly 5N²/4−1

**Independent-register model**, with the seed contribution supplied. At dyadic depth N≥4, k≥N adjacent bulk apices modulo eight require exactly **Nk+N²/4−1** interval reads. In particular at full width the cost is **5N²/4−1**: depth and width 64 give **5,119**. This lies between the [mod-four full-width constant 7/6](https://github.com/eliottcassidy2000/math/blob/d08967c3930c93bc40c44dd971a0b4e528335de4/research/gilbreath-joint-apex-exact-dyadic-period-pooling-law.md) and the [odd-factor wide-strip constant 3/2](https://github.com/eliottcassidy2000/math/blob/2e7d1116ebe4b34c7b2e247e415cbe20aa366701/research/gilbreath-joint-apex-odd-modulus-wide-strip-optimum.md). No prime-wall bound is claimed.

## Balanced components on a whole dyadic period

An apex modulo eight uses overlap sums modulo four. For row exponent n, its prefix charge polynomial is G_n(X)=(1−X)(1+X)^(n−1). Each balanced component has a Boolean indicator v satisfying G_n(E)v=0 mod four on the k starting positions. A tree per balanced component suffices, and the same component condition is necessary on the all-zero adaptive transcript.

Let P be the least power of two at least n (including equality). Reducing the relation mod two gives (1+E)^n v=0, hence period P. Because the indicator has values 0 or 1, equality of overlapping residues mod two is also literal equality. For k≥P we observe a whole period and impose every mod-four cyclic equation. Hence balanced parts are lifted from a partition of the P residues by binary vectors in the cyclic kernel.

For a power-of-two q≥2, work in (Z/4)[X]/(X^q−1). The binomial row gives (1+X)^q=2(1+X^(q/2)). For n≥q+1 this implies
`G_n = 2(1+X)^(n−q/2)`,
where the factor multiplying 2 need only be read over F₂ with X^q=1. This cyclic polynomial vanishes exactly when n≥3q/2. Thus a whole coset of a q-period itself is a balanced indicator exactly at that threshold, in this range. For q=1 all constant indicators are balanced directly. At the boundary n=q, the cyclic expression is instead

    G_q = 2(1 + X^(q/2) − (1+X+...+X^(q−1))) mod four.

It vanishes at q=2 but not at q≥4.

## Exact maximum component counts

For n=1 or 2 the answer is P components (directly G₁=1−X, G₂=1−X²). If n=P≥4, a singleton is not balanced by the boundary expression; cosets of period P/2 are balanced, so the answer is P/2.

Otherwise P/2<n<P. The mod-two recurrence makes each balanced part use an even number of residues, since (1+E)^(P−1) gives their total parity. A weight-two component must use antipodal residues: its generating polynomial is X^i(1+X^d), and the mod-two condition requires its (1+X)-multiplicity 2^v₂(d) to be at least P−n. When n<3P/4 this is greater than P/4, leaving only d=P/2. Such an antipodal pair is a single coset of period P/2, which fails the mod-four threshold in this range. Thus at least four residues are required, and cosets of period P/4 attain four. When n≥3P/4 the antipodal pairs are themselves balanced. So the answer in the non-power case is P/4 below 3P/4 and P/2 at or above it.

The interval cost on each row is n+k minus its maximum component count. For a dyadic band Q≤n<2Q with Q≥4, those counts sum to 3Q²/4. The first two bands contribute 1+4, and row n=N contributes N/2. The total component count for 1≤n≤N is N²/4+N/2+1. Subtraction from Nk+N(N+1)/2 proves the formula.

## Exact small replay

```js
function groups(n,k){
  let B=[1];
  for(let i=1;i<n;i++)B=Array.from({length:B.length+1},
    (_,j)=>((B[j]??0)+(B[j-1]??0))&3);
  const W=Array.from({length:n+1},(_,j)=>((B[j]??0)-(B[j-1]??0))&3);
  const V=Array.from({length:n+k},(_,j)=>Array.from({length:k},
    (_,i)=>W[j-i]??0).reduce((s,x,i)=>s|(x<<(2*i)),0));
  const X=new Uint16Array(1<<V.length),D=new Int16Array(X.length);
  const add=(a,b)=>((a^b)^(((a&b)&0x5555)<<1))&65535;
  for(let a=1;a<X.length;a++){
    const b=a&-a; X[a]=add(X[a^b],V[31-Math.clz32(b)]);D[a]=-1;
    if(X[a])continue;
    D[a]=1;
    for(let s=(a-1)&a;s;s=(s-1)&a)
      if((s&b)&&!X[s]&&D[s]>0&&D[a^s]>0)D[a]=Math.max(D[a],D[s]+D[a^s]);
  }
  return D.at(-1);
}
const G=Array.from({length:8},(_,i)=>groups(i+1,8));
if(G.join()!=="1,2,2,2,2,4,4,4")throw Error(G);
```
