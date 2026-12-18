# Square-sum paths cannot be built from logarithmically short Collatz joins

The [chord-cap density calculation](https://github.com/eliottcassidy2000/math/blob/127db08eebb8f35ea43b02ed39850b813028b037/research/first-25-chord-cap-square-sum-signed-collatz-density.md) shows that single odd Collatz steps are sparse among square-sum edges. Allow much more: two trajectories may enter from either endpoint, even divisions are free, and their first shared value need not lie inside the square-sum board or the chord cap. The cost is the **total** number of odd affine moves on both arms. Even endpoints are allowed. The [earlier two-arm bound in shortcut time](https://github.com/eliottcassidy2000/math/blob/07a94f16bcc4b5ca405c321ffc8776816bab2be3/research/chorded-gauss-cap-one-apex-hamilton-and-long-collatz-joins.md) charges every shortcut, including the even-only ones. Its affine intersection idea is the common starting point. The new bound prices only odd moves and uses a total-valuation count because the chargeable word is otherwise unbounded in the number of free even moves.

Put L=log₂N. Among square-sum edges on vertices 1,…,N, there are only o(N) edges admitting a join of cost at most:
- **2L/25** if each arm uses a fixed sign (the two arms may choose their signs independently);
- **L/15** even if the sign is allowed to change independently at each odd move.

In particular, any Hamiltonian path on the board, when one exists, must use costlier joins on all but o(N) of its edges. The same count applies to any subset of edges selected by the chord. This does not assume Collatz convergence, and it is not a theorem that most pairs fail to join at arbitrary depth.

## One valuation-word pair permits at most one point on each square-sum slice

A shared even endpoint can be halved to an odd endpoint at no extra odd cost. Normalize each arm as an initial run of halvings and one mandatory halving after each odd move, with additional halvings allowed after each odd move. If an arm starts at x≤N and has a odd moves and H halvings, its positive terminal value is at most 4^a x/2^H, since 3u±1≤4u for u≥1. Thus H≤L+2a. Across two arms with j odd moves there are j+2 slots for the extra halvings, with sum at most floor(2L)+j. The number of assignments is at most C(floor(2L)+2j+2,j+2), for each of j+1 splits of the odd count between arms.

Once signs and halving slots are fixed, the endpoints of the arms are affine functions of their starts with positive slopes. Equating them and imposing x+y=k² fixes at most one ordered real pair: after substitution the coefficient of x is the **sum** of the two slopes, not their difference. Integrality, parity words, and first-hit tests can only reduce this count. There are at most √(2N) square-sum slices.

## Explicit sublinear exponents

Let K be the cost limit and P=floor(2L)+2K. Bounding the two extra stars-and-bars marks by (P+2)² gives the overall upper bound

    √(2N) · (K+1)(P+2)² · α · Σ_(0≤j≤K) C(P,j),

with α=4 for fixed signs and α=2^K for independently changing signs. For 0<r<1 the binomial sum is at most r^(−K)(1+r)^P. At K=floor(2L/25) use r=1/26; at K=floor(L/15) use r=1/31. The powers of N are respectively

    1/2+(2/25) log₂(27²⁷/26²⁶),
    1/2+(1/15) log₂(2·32³²/31³¹).

Both are less than 1; the code verifies the equivalent integer inequalities. The remaining factor is O((1+log N)³). The order √N cannot be replaced by a smaller universal baseline even at zero odd cost: (6r²,3r²) has square sum (3r)² and the larger immediately halves to the smaller. Such edges need not survive a specific cap.

## The 144 and 1,440 chord comparison

Use the [rounded-octant chord](https://github.com/eliottcassidy2000/math/blob/d928023fbfe7e53a33c2b85615c899f39cd79278/research/littlewood-pell-octant-chord-young-cap-chan-pak-144.md) to compare like with like. On the cap at radius 144 there is no single odd-to-odd mark, but **one** edge has total join cost one when even endpoints are admitted: (118,78), which joins at 59. At radius 1,440 there are **six** cost-one cap edges, including the inherited odd mark 1283→481. Through cost eight, the two caps have 26 and 250 such edges, respectively. Counts allow different fixed signs on the two arms and use absolute first common futures, not a match of their terminal residues.

```js
if(!(27n**108n < (1n<<25n)*26n**104n))throw Error("fixed sign exponent");
if(!(4n*32n**64n < (1n<<15n)*31n**62n))throw Error("mixed sign exponent");

function census(N,K){
 const S=Math.floor(N/Math.sqrt(2)), d=Array.from({length:N+1},()=>null);
 const odd=x=>{while(x%2===0)x/=2;return x;};
 for(let x=1;x<=N;x++){
  const m=new Map();for(const s of [1,-1]){let y=odd(x);for(let j=0;j<=K;j++){if(!m.has(y)||m.get(y)>j)m.set(y,j);y=odd(3*y+s);}}
  d[x]=m;
 }
 let all=Array(K+1).fill(0),cap=Array(K+1).fill(0);
 for(let x=2;x<=N;x++)for(let y=1;y<x;y++)if(Number.isInteger(Math.sqrt(x+y))){
   let t=Infinity;for(const [v,k] of d[x])if(d[y].has(v))t=Math.min(t,k+d[y].get(v));
   if(t<=K){all[t]++;if(x*x+y*y<=N*N&&S*x+(N-S)*y>=S*N)cap[t]++;}
 }
 return {all,cap};
}

const [a,b]=[census(144,8),census(1440,8)];
if(a.cap.join()!=="0,1,2,5,6,3,4,2,3"||b.cap.join()!=="0,6,8,21,29,27,45,54,60")throw Error("cap");
```
