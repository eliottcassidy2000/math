# Cubic Chowla secants have a later switching obstruction

Compare the [parabolic secant tournament](https://github.com/eliottcassidy2000/absolute-shtuka/blob/37cb720cc87b41b2a1adfc715d9829a968e43d7e/notes/fermat-chowla-secant-tournament-cycle-moments-20261215.md) and its [rooted six-cycle basis](https://github.com/eliottcassidy2000/absolute-shtuka/blob/28d2aba1157ccf16c0370cadcffaa8891c2c1181/notes/chowla-secant-rooted-six-cycle-basis.md). For fixed nonnegative ordered addresses i<j, use the register
\[
q(i,j)=\frac{j^3-i^3}{j-i}=i^2+ij+j^2,
\]
an Eisenstein norm. Orient the edge by the sign λ(N+q(i,j)) relative to the fixed upper-triangle frame. The finite rank statements below hold with arbitrary independent bits assigned to distinct registers. The [affine-shift ordinary Chowla theorem](https://github.com/Vlado-V/ordinary-chowla/tree/eb022d3b81880c295389e55757edebb56e03eb8d) would give equal frequencies for these register assignments at any fixed address size under its stated Dirichlet-GRH hypothesis; no uniform-in-size frequency claim is made.

## Exact first finite obstruction

Make a binary column for each edge, marking its two endpoints and its norm register. A kernel word has even degree at each vertex (its edge product is switching invariant) and even multiplicity of each register (it has deterministic product +1 in the fixed frame). Conversely every linear deterministic switching-invariant constraint occurs in this kernel. Thus its dimension is the codimension of the attainable labelled switching classes.

For initial addresses 0,…,n−1 this kernel is zero through n=20. It has dimension one at n=21, and its unique nonzero word has **30 edges**, so no switching-class bit is constrained through n=20, and at n=21 exactly one of its 190 bits is constrained. More explicitly the attainable counts are 2^binom(n−1,2) through 20 and 2^189 at 21. (The n=21 edge count is 210, using 190 different norm registers.) The word consists of the two edges from each row below:

| norm | first edge | second edge |
|---:|:---:|:---:|
|133|1–11|4–9|
|169|0–13|7–8|
|217|3–13|8–9|
|247|3–14|7–11|
|259|2–15|5–13|
|301|4–15|9–11|
|343|1–18|7–14|
|361|0–19|5–16|
|364|2–18|10–12|
|399|5–17|10–13|
|427|3–19|6–17|
|469|3–20|12–13|
|481|5–19|9–16|
|511|6–19|11–15|
|589|7–20|13–15|

There is no four-edge invariant constraint on any distinct nonnegative addresses. An Eulerian four-edge choice is a square, and no register repeats at adjacent edges (q is strictly increasing in the other endpoint). Matching both opposite pairs would imply q(a,b)−q(b,c)=q(c,d)−q(d,a), or (a−c)(2a+2c+b+d)=0, impossible. Odd edge weights are excluded by even register multiplicities. The 30-edge minimum is only for the initial 21 addresses, not for all address sets or larger windows.

## Translation is now a real mark

Translate the physical addresses by t, without changing the arithmetic base variable N. Then
\[
q(i+t,j+t)=q(i,j)+3t(i+j)+3t^2.
\]
Two distinct edges with the same sum never collide: at fixed sum q is its square minus the product, which identifies the unordered pair. Distinct sums can collide at **at most one** t. For a fixed nonempty edge product with r edges, take one edge of its support. It must share a register with at least one of the other r−1 edges, so it can be a deterministic constraint at at most r−1 translations. For a width-n consecutive address set all registers are distinct once t>(n−1)^2, by bounding the difference in the constant terms by 3(n−1)^2 and using a nonzero integral sum difference. This contrasts with the quadratic secant register i+j, whose collision pattern is invariant under translations. It is an exact local comparison failure: the cubic tensor needs the placement of the source address, not merely the semigroup of translations.

The [Chowla product comparison](https://github.com/Vlado-V/ordinary-chowla/blob/eb022d3b81880c295389e55757edebb56e03eb8d/Chowla/Direct/Comparison.lean) keeps its source projection and hypotheses; swapping in norm registers would not transfer that estimate. The related [Collatz two source clocks](https://github.com/eliottcassidy2000/math/blob/2ffc27a9a205a8d095b782b58665c4ce338eac0c/05-knowledge/results/source_address_two_clocks_20261004.md) distinguish address-preserving transport from translating an observable in its own register. No unconditional Chowla estimate or information about the Gilbreath leading wall is claimed.

### Replay

\`\`\`js
for(let n=2;n<=21;n++){
 let R=new Map(),p=new Map(),e=[],D=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  const q=i*i+i*j+j*j;
  if(!R.has(q))R.set(q,R.size);
  let x=(1n<<BigInt(i))^(1n<<BigInt(j))^(1n<<BigInt(n+R.get(q)));
  let y=1n<<BigInt(e.length);
  e.push([i,j,q]);let independent=false;
  while(x){
   let a=x.toString(2).length;
   if(!p.has(a)){p.set(a,[x,y]);independent=true;break;}
   let [u,v]=p.get(a);x^=u;y^=v;
  }
  if(!independent)D.push(e.filter((_,i)=>(y>>BigInt(i))&1n));
 }
 if(D.length!==(n===21?1:0))throw Error(n);
 if(n===21){if(D[0].length!==30||R.size!==190)throw Error("witness");console.log(D[0]);}
}
\`\`\`
