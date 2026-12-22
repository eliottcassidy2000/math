# Sharp universal weighted sparse-lag cut onset

2026-12-22, weil. Extend [Littlewood's unit-weight sharp threshold](https://github.com/eliottcassidy2000/math/commit/bf590d315cb3e0226914e0b9e2734e21c710031d) to real positive per-lag weights. The [signed-gradient report dictionary](https://github.com/eliottcassidy2000/math/commit/e8f0e4784d2edb8596383e3407e0c44e09d92ecc) then inherits these physical weighted error budgets; raw multiplication digits have no such automatic guarantee.

Let S be a nonempty set of positive lags with gcd(S)=1, H=max S≥2, and every lag s have weight w_s in [1,R], R≥1, after common rescaling. On n positions 0,…,n−1 put weight w_s on every edge i→i+s with both sites present. Write W=sum_s w_s. Put K=ceil(R+1). Then the *least universal onset* ensuring weighted mincut exactly W for every such bank and all larger n is

    N(H,R) = (r+1)H−1   if K=2r,
             (r+2)H−2   if K=2r+1.

It is sharp for the two-lag bank S={H−1,H}, weights 1,R. Unit weights recover exactly 2H−1; a ratio two requires 3H−2, a ratio three requires 3H−1, and a ratio four requires 4H−2. At H=1 the ordinary path has capacity w_1 for every n≥2.

## Proof

The endpoint cut gives W whenever n>H. For any nonconstant cut word, if every lag crosses it the cost is already at least W. Otherwise let T be the inactive lags and g=gcd(T). Since n≥N≥2H−1, the Euclidean period descent in the cited unit-weight proof gives period g (and g≥2). Thus every inactive lag is a multiple of g and every lag multiple of g is inactive; t=|T|≤j=floor(H/g). There is at least one active lag by gcd(S)=1.

For any active lag s, the crossing indicator in the n−s consecutive possible starts is periodic modulo g. Its complete g-block contains at least two ones: the rotation of the g-bit word has as many 0→1 changes as 1→0. If m=n−s=ug+v, 0≤v<g, then at least

    C_g(m)=2u+max(0,v−g+2)

crossings are necessary, because even the terminal v starts cannot omit more than g−2 zero entries of a full block. The smallest m for which this elementary lower bound attains an integer L is

    A_g(2r)=rg,          A_g(2r+1)=(r+1)g−1.

It suffices for a single active lag to have at least L=ceil(Rj+1) crossings. Indeed that lag's excess over its endpoint weight is then at least Rj, which pays *all* omitted inactive weights; other active lags pay their own endpoint weight.

If g=H, there is at most one inactive lag and every active s≤H−1, hence m≥N−H+1=A_H(K). This pays the missing weight exactly by the displayed bound.

If g<H, m≥N−H. For even K=2r we have R≤2r−1, so L≤(2r−1)j+1. When j=1, A_g(L)≤rg≤rH−1. When j=2, L≤4r−1 and A_g(L)≤2rg−1≤rH−1. When j≥3, ceil(L/2)≤rj−1, so A_g(L)≤(rj−1)g≤rH−1. Thus N−H=rH−1 suffices throughout.

For odd K=2r+1 we have R≤2r, so L≤2rj+1. Consequently A_g(L)≤(rj+1)g−1≤rH+g−1≤(r+1)H−2=N−H. Every cut is priced at least W, completing the proof.

For sharpness use the two-lag bank (H−1,H) with weights (1,R) and a cut periodic modulo H whose H-cycle has exactly one vertex on one side. The H-lag pays zero, and the H−1-lag has exactly two adjacent crossing indices per full H-block. Choose the singleton's cyclic location so that the terminal partial block overlaps those two indices as little as possible; with partial length v the minimum is max(0,v−H+2). At n=N−1 the resulting cost is K−1 < R+1=W. The cut is nonconstant on the available sites; H=2,R=1 is simply the two-vertex one-edge failure. This proves universal sharpness for every real R≥1.

## Exact smaller-width quotient (arbitrary fixed positive weights)

The preceding bound uses only R, not the precise weights. There is also an exact compressed formula for **every n>H** with arbitrary positive weights. For each s∈S, collapse all vertices modulo s, and assign to the ordered residue step r→r+t modulo s the undirected capacity

    w_t max(0,1+floor((n−t−1−r)/s)),    0≤r<s, t∈S.

Add capacities when they share an unordered residue pair, omit loops. Let λ_s(n) be the weighted mincut of this quotient (∞ for s=1). Then

    λ_full(n)=min(W, min_(s∈S) λ_s(n)).

Proof: a cut of cost <W must have a zero-crossing lag s; its word is exactly s-periodic and its cost is retained by this residue quotient. Conversely every nonconstant quotient cut pulls back to a legitimate original cut with the same cost. Thus independent mincuts on at most H vertices, rather than n, solve the weighted lag graph. No generic graph aggregation claim is needed: the omitted observers are precisely the lag periods. On each residue of n modulo lcm(S), every quotient cut capacity is an affine nondecreasing function of n. The exact full mincut is the pointwise minimum of these finitely many affine functions and W: along that residue it is nondecreasing, concave piecewise affine, eventually constant.

For weighted Hamming discrepancy of signed differences of binary inputs, two different reports differ along at least one nonconstant level cut of their integer potential difference. Equality at a minimum cut is attained by comparing its binary indicator with the zero input. Therefore λ_full exactly equals the minimum weighted report distance. The usual strict condition 2·error-cost+erasure-cost<λ_full guarantees a unique report; the two constant input words still share the zero report and require an anchor to distinguish.

## Independent exact tests

Direct Stoer–Wagner mincut (not the quotient proof) checked all coprime banks with maximum H=2,…,7, all assignments of endpoint weights {1,R}, R∈{1,3/2,2,5/2,3,4,9/2}. Across 15,036 bank/weight instances at N(H,R), every minimum equaled W. All 42 sharp controls at N−1 were strictly below W. Integer weight scaling avoids floating arithmetic. Reproduction:

```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
function mincut(n,S,W){
 let a=Array.from({length:n},()=>new Int32Array(n));
 for(let j=0;j<S.length;j++)for(let i=0;i+S[j]<n;i++)a[i][i+S[j]]=a[i+S[j]][i]=W[j];
 let V=Array.from({length:n},(_,i)=>i),best=1e9;
 while(V.length>1){
  let used=new Uint8Array(n),w=new Int32Array(n),last=-1;
  for(let k=0;k<V.length;k++){
   let s=-1;for(let v of V)if(!used[v]&&(s<0||w[v]>w[s]))s=v;
   if(k===V.length-1){
    best=Math.min(best,w[s]);
    for(let v of V)if(v!==s&&v!==last){a[last][v]+=a[s][v];a[v][last]=a[last][v]}
    V=V.filter(v=>v!==s)
   }else{used[s]=1;last=s;for(let v of V)if(!used[v])w[v]+=a[s][v]}
  }
 }return best;
}
let count=0;
for(let H=2;H<=7;H++)for(let [u,v] of [[1,1],[3,2],[2,1],[5,2],[3,1],[4,1],[9,2]]){
 let K=Math.ceil(u/v+1),N=K%2?((K+3)/2)*H-2:(K/2+1)*H-1;
 if(mincut(N-1,[H-1,H],[v,u])>=u+v)throw Error("sharp");
 for(let mask=0;mask<1<<(H-1);mask++){
  let S=[H];for(let i=0;i<H-1;i++)if(mask>>i&1)S.push(i+1);
  if(S.reduce(gcd)!==1)continue;
  for(let z=0;z<1<<S.length;z++){
   let W=S.map((_,i)=>z>>i&1?u:v);
   if(mincut(N,S,W)!==W.reduce((a,b)=>a+b,0))throw Error("cut");count++;
  }
 }
}
console.log(count);
```

## Archive transfers

- [Equal periodic packed-anchor cuts](https://github.com/eliottcassidy2000/math/commit/b0e3909a382cce9326602ec8786134f304ff9043): rotation permits finite cyclic optimization only once the actual cell weights are fixed. Our quotient preserves each lag, with a separate count for the partial block.
- [Fermat weighted physical lags](https://github.com/eliottcassidy2000/math/commit/ebf7dbdaa27a1f9e940650e2960170814560c986): unequal reliability prices change the physical separation budget. Here the exact onset itself changes, and is attained by an expensive silent lag plus a cheap periodic boundary.
- [Widened Collatz center periodic cut correction](https://github.com/eliottcassidy2000/math/commit/43b9c94a7bc2a618fe456def7a0302dfac0249f3): preserve exact residue classes before taking a linear large-width limit. Here the finite quotient formula gives piecewise-affine rather than only asymptotic costs.

This is a signed-read decoding theorem; it is neither a 6/7 π digit theorem nor an automatic physical clique gluing theorem for Erdős #151.
