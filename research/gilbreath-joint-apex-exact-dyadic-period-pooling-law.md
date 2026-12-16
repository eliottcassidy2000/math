# Exact joint Pascal pooling at every strip width

This completes the fault-free independent-register count for the [adjacent-apex pooling scheme](https://github.com/eliottcassidy2000/math/blob/ea4b930936425b1f74de796d70e23fda2c6a57e0/research/gilbreath-joint-apex-pool-scaling-fractal-width.md). The seed contribution is known; the k simultaneous bulk apices are read modulo four. The formula covers the linear-width range and does not require a zero-sum partition search. It is not a result about the absolute prime-wall height.

For a row with binomial charge exponent n≥1, let P be the **strictly next** power of two above n, and let A_k(n) count the nonzero charges in its n+k prefix sites. In the notation of the earlier work, A_k(n)=|S_n+[0,k−1]|, where S_n is the Lucas support. The exact number of interval queries, even adaptive, is

    [ A_k(n) + max(0,n+k−P) ] / 2.

## Why the component indicators are periodic

A query is an edge between two prefix sites. Its connected components must each have XOR of charge labels zero, and a spanning tree on each such component suffices. This criterion also holds along the all-zero adaptive transcript: adding one to all prefix bits in an unbalanced component changes a target without changing the reports. Thus the optimum is the number n+k of sites minus the greatest possible number of balanced parts, counting isolated zero-charge sites.

For a component indicator v=(v₀,…,v_(n+k−1)) its k coordinate balance equations are

    Σ_(j=0,…,n) binom(n,j) v_(i+j) = 0 mod 2,    i=0,…,k−1.

In other words (1+E)^n v=0 on the whole available range, where E is forward shift. Such a prefix extends uniquely to an infinite sequence satisfying the recurrence: the coefficient of the newest entry is one. Multiplying the recurrence by (1+E)^(P−n) gives (1+E)^P=1+E^P, so the extension is P-periodic. Its XOR over one period is zero as well because (1+E)^(P−1)=1+E+…+E^(P−1) and P−1≥n.

If n+k≥P, every nonempty balanced component must therefore use at least two residues in a full period. Since the components partition those residues, there are at most P/2. This is attained by pairing each residue with its antipode P/2 away and assigning all its copies to the same component. Those indicators have period P/2 and hence satisfy (1+E)^n=0, since n≥P/2. There are no zero-charge sites in this range (a singleton would contradict the same even-period rule). The cost is n+k−P/2.

If n+k≤P, write Q=P/2, n=Q+m. By Lucas the binary Pascal word has two copies of the m-th word, separated by Q. When m+k≤Q their two dilated supports do not meet. Every nonzero charge vector occurs in a matched pair at corresponding offsets in the two copies. No nonzero label can be a singleton, so these pairs give the exact cost A_k(n)/2. The two rules agree on the boundary n+k=P.

## Depth-wide consequence

Sum the per-row formula for n=1,…,N. For dyadic depth N and any width k≥N/2, every non-power n already lies in the full-period regime; a power-of-two row costs exactly k in either regime. Counting the groups in each dyadic n-band gives

    exact total = Nk + (N²−3N+2)/6,    k≥N/2.

In particular at k=N it is (7N²−3N+2)/6, asymptotic to 7N²/6. At depth 64, widths 32 and 64 take **2,699 and 4,747**, respectively. For smaller k≤N the correction to half the active-site count is only O(k²(1+log(N/k))): in a band larger than 2k only the last k−1 rows contribute the triangular remainder, and smaller bands contain O(k) rows altogether.

## Small exact replay

```js
function brute(n,k){
  let G=1;for(let i=0;i<n;i++)G^=G<<1;
  const V=Array.from({length:n+k},(_,j)=>{
    let x=0;for(let i=0;i<k;i++)if(j>=i&&(G>>(j-i)&1))x|=1<<i;
    return x;
  });
  const X=new Int16Array(1<<V.length),D=new Int16Array(X.length);
  for(let a=1;a<X.length;a++){
    const b=a&-a;X[a]=X[a^b]^V[31-Math.clz32(b)];D[a]=-1;
    if(X[a])continue;
    D[a]=1;
    for(let s=(a-1)&a;s;s=(s-1)&a)
      if((s&b)&&!X[s]&&D[s]>0&&D[a^s]>0)D[a]=Math.max(D[a],D[s]+D[a^s]);
  }
  const P=2**(1+Math.floor(Math.log2(n)));
  const want=(V.filter(Boolean).length+Math.max(0,n+k-P))/2;
  if(V.length-D.at(-1)!==want)throw Error([n,k,want]);
}
let cases=0;
for(let n=1;n<=10;n++)for(let k=1;k<=10;k++)if(n+k<=17){brute(n,k);cases++;}
if(cases!==94)throw Error(cases);
```
