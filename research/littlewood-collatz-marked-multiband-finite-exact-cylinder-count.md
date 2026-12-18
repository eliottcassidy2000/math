# Exact finite count for a marked multiband Collatz itinerary

[Ramanujan's marked-band compiler](https://github.com/eliottcassidy2000/math/blob/07ee0f9dd0d2168a3dcc6de84f00ad740ada97e8/research/collatz-marked-multiband-mechanical-halving-compiler.md) recovers the rotation words once the minimum is large. The linear word bound itself needs **no large-minimum hypothesis**. And one integer congruence per piece counts actual odd trajectories at finite height, even when a piece is too short to realize a pair.

Let m≥3 be an integer and b_0,…,b_L a prescribed sequence of nonnegative band labels. Put M_i=2^b_i·m and write u_i=x_i/M_i in [1,2). At step i the only possible normalization is

    u_{i+1}=(3u_i+1/M_i)/2^c,   c=1 or 2,
    a_i=c+b_i−b_(i+1).

The branch cut is 3u_i+1/M_i=4. The two image intervals are disjoint: the c=2 image is bounded above by (6+1/M_i)/4, strictly less than the c=1 lower bound (3+1/M_i)/2. Discard any piece with a_i<1. These are injective, time-dependent maps of subintervals of [1,2); every cut therefore has at most one pullback to the starting interval. At most L cuts give at most **L+1** nonempty pieces, with no assumption that exact thresholds retain their asymptotic ordering.

Maintain the affine prefix x_j=(3^j x_0+C_j)/2^H_j, starting C_0=H_0=0. To append a_j>0, use C_(j+1)=3C_j+2^H_j and H_(j+1)=H_j+a_j. Split a piece at the rational pullback of the normalization cut and keep half-open endpoints. For each finished piece, report exactly the starting integers in its interval lying in the single residue class

    3^L x_0+C_L ≡ 2^H_L (mod 2^(H_L+1)).

This forces every prefix odd, not just the last. For j<L, modulo 2^(H_j+1) the final numerator is 3^(L−j)(3^j x_0+C_j)+3^(L−j−1)2^H_j: all later added terms vanish because the exponents strictly increase. The final congruence forces that expression to vanish. Since 3 is odd, the prefix numerator is therefore congruent to 2^H_j, so the integer prefix is odd and each halving exponent is exact. The reverse implication is immediate. For integer addresses [l,u) on a piece, residue r_0 mod Q gives exactly floor((u−1−r_0)/Q)−floor((l−1−r_0)/Q) actual starts.

The terminal image sends this exact residue cylinder to spacing 2·3^L, as in the [final-width itinerary bound](https://github.com/eliottcassidy2000/math/blob/fbe0b4ef46478dba9b5a7c3887ed09d2f80459a6/research/littlewood-collatz-one-cut-image-width-and-two-step-height.md). Because different pieces have disjoint final images, the total number of starts is strictly below L+1+M_L/(2·3^L). In particular the width term uses the named **terminal** band, even if the itinerary starts above it.

A finite counterexample to using the rotation-word list without its height hypothesis is m=5: the start 9 follows 9→7→11→17→13→5, with bands (0,0,1,1,1,0) and exponents (2,1,1,2,3). Its total 9 halvings is impossible for the ideal rotation on a return to band zero because ceil(log₂(3^5))=8. The exact compiler finds a single occupied piece, start interval [9,10), with residue 9 mod 1024. Separately, direct enumeration matched the cylinder count on all 3,726 tests m=3,…,48, b_0=0, b_1,…,b_4∈{0,1,2}.

```js
function marked(m,b) {
  const M=b.map(x=>m<<BigInt(x)), result=[];
  const ceil=(n,d)=>n>=0n?(n+d-1n)/d:n/d;
  const floor=(n,d)=>-ceil(-n,d);
  let pieces=[{l:M[0],u:2n*M[0],A:1n,C:0n,Q:1n,word:[]}];
  for(let j=0;j+1<M.length;j++){
    const next=[];
    for(const {l,u,A,C,Q,word} of pieces){
      const cut=ceil((4n*M[j]-1n)*Q-3n*C,3n*A);
      for(const c of [1,2]){
        const a=c+b[j]-b[j+1]; if(a<1)continue;
        const ll=c===1?l:(l>cut?l:cut), uu=c===1?(u<cut?u:cut):u;
        if(ll<uu)next.push({l:ll,u:uu,A:3n*A,C:3n*C+Q,Q:Q<<BigInt(a),word:[...word,a]});
      }
    }
    pieces=next;
  }
  for(const {l,u,A,C,Q,word} of pieces){
    const q=2n*Q;
    // Solve A*x+C=Q modulo q by lifting one bit at a time.
    let r=0n;
    for(let bit=1n;bit<q;bit*=2n)if(((A*r+C-Q)&bit)!==0n)r+=bit;
    result.push({word,l,u,r,q,count:floor(u-1n-r,q)-floor(l-1n-r,q)});
  }
  return result;
}
```
