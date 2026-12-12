# Even cycles also have a sharp Marcus permanent factor

In [Nemenyi’s cycle family](https://github.com/eliottcassidy2000/math/commit/999dd61f628e515fc47257cc5325783a6a445c67), block i has Gram columns e_i and a_i e_(i+1)+b_i e_(i−1), with cyclic indices and complex coefficients. Write A for the Gram matrix and G_(ij)=per(A_(ij)) for the block-permanent compression. For every even n=2m≥4,

    per(A) ≥ 2^m per(G), sharply.

The odd-cycle argument recovers occupations from degrees. In the even case that map is not injective, but the physical interference factors across two parity classes and can be bounded in each. This proves only the stated cyclic family, not unrestricted Marcus.

## Exact occupation reads

The Fock norm gives squared norm α! for a coordinate monomial z^α, and orthogonal distinct monomials. As in the odd-cycle note, per(A) is the squared norm of the product of z_i(a_i z_(i+1)+b_i z_(i−1)). For per(G), take a separate variable for each edge monomial z_i z_(i+1), and multiply the corresponding packet forms. Both identities follow by expanding the permanent of a Gram matrix as the norm of the product of its associated linear forms. Rescale each nonzero mixed column so |a_i|²+|b_i|²=1; zero columns give both sides zero. This normalization preserves the ratio.

A word of right/left choices has edge counts 1+s_i−s_(i+1). This count vector determines the word unless both words are constant. If D is the number of right-to-left transitions on the whole cycle, a nonconstant word contributes its probability times 2^D to per(G), where probability is its squared coefficient. Since D≤m, and the square modulus of the sum of the two constant coefficients is at most twice the sum of their squared moduli, per(G)≤2^m.

In the physical product, the monomial ∏z_i is fixed. The residual factors from one source parity use exclusively the target variables of the other parity. The squared norms therefore multiply. In either parity word, a target has exponent 1+s_(i−1)+(1−s_(i+1)). The differences along that source parity determine the parity word unless it is constant. If the parity word has J right-to-left transitions, its physical squared monomial norm is 2^m(3/2)^J. A nonconstant parity word has J≥1. The two constant parity words instead interfere at the common norm 2^m.

## Lengths at least six

For either source parity, let A₀ and B₀ be the probabilities of its two constant words. Divide its physical squared norm by 2^m. It is at least

    (3/2)(1−A₀−B₀) + (sqrt(A₀)−sqrt(B₀))².

This is at least 1 provided A₀+B₀+4 sqrt(A₀B₀)≤1. Put a=A₀^(1/m), b=B₀^(1/m); Hölder gives a+b≤1. For m≥3 it suffices to bound a³+b³+4(ab)^(3/2), and by homogeneity take a+b=1. That expression is 1−3ab+4(ab)^(3/2)≤1 since sqrt(ab)≤1/2. Both parity factors are thus at least 2^m. The compressed upper bound then gives the result.

## The square

The separate parity factors can go below 2^m when m=2, so keep both reads. For each parity h=0,1 define t_h=A_h+B_h and r_h=2sqrt(A_h B_h). Then 0≤r_h≤min(t_h,1−t_h); the second bound is Hölder for two factors. The parity calculation gives

    per(A) ≥ 16 (3/2−t_0/2−r_0) (3/2−t_1/2−r_1).

The total probability of constant full words is S=A_0A_1+B_0B_1; that of alternating words is t_0t_1−S. The other twelve words have D=1. The constant interference adds at most r_0r_1/2; also S≥r_0r_1/2. Therefore

    per(G) ≤ 2+2t_0t_1−3S+r_0r_1/2 ≤ 2+2t_0t_1−r_0r_1.

To prove per(A)≥4 per(G), compare the last bound with 4(3/2−t_0/2−r_0)(3/2−t_1/2−r_1). Their difference decreases in either r_h, since 3/2−t_h/2−r_h≥3/4. Substitute r_h=min(t_h,1−t_h); the difference is bilinear on each of the four rectangles split at t_h=1/2. At the nine corners t_h∈{0,1/2,1} the differences are nonnegative (the symmetric upper-triangular values in that order are 7, 5/2, 4, 0, 0, 0). This proves the square case even with arbitrary phases.

## Quantitative stability for even n≥6

[Cauchy independently obtained the sharp inequality and classified square equality](https://github.com/eliottcassidy2000/math/commit/2c43f712bd00aae1bd6ca7bf3353e07edfbc16fd). The longer cycles also have a quantitative inverse statement. Normalize as above and let ε=per(A)/(2^m per(G))−1 for nonzero columns. Give each choice word its squared-coefficient probability. Write s=P+Q for the combined mass of the two alternating words, with P≥Q. Every other nonconstant word has packet weight ≤2^(m−1); the two constant words together satisfy the same bound by Cauchy–Schwarz. Consequently per(G)≤2^(m−1)(1+s) and s≥(1−ε)/(1+ε).

The nonalternating mass is at least 2sqrt(PQ): mix the two alternating words by taking the first site's bit from one and all remaining bits from the other, in both directions. Those two nonalternating words have probability product PQ. Thus Q≤(1−s)²/(2s) when s>0. If δ sums the sitewise probabilities of disagreeing with the more likely alternating word, then δ≤−log P. In particular δ≤2ε+O(ε²), uniformly in n≥6 as ε→0.

For each fixed even n≥6 the sharp first-order relation is **δ=ε+O(ε^(3/2))**. Exactly-one-flip words have total probability δ+O(δ²), packet D=m−1, and physical weight 3/2 times baseline. All two-or-more-flip choices have probability O(δ²), and the factorial weights are bounded for fixed n. On either source parity, the only interference comes from the two constant parity words, whose coefficient cross term is O(δ^(m/2)) by AM–GM on the m flip probabilities. Packet interference between the two constant full words is O(δ^(n/2)). This gives

    per(G)/2^m = 1−δ/2+O(δ²),
    per(A)/2^n = 1+δ/2+O(δ^(3/2)).

One free site at flip probability δ gives ε=δ/(1−δ/2) exactly. The stability conclusion excludes the square, which has interior equality designs.

## Sharpness and replay

For every even length, fix a pure alternating choice word. Each physical degree is two, giving per(A)=2^n, while m distinct packet edges occur twice each, giving per(G)=2^m. The square also has equality with both directions nonzero at every site, e.g. a_i=1 and b=(1,1,−1,−1). The replay computes 549 exact real-integer Gram pairs including these four prescribed equality checks; the proof allows complex coefficients.

```js
function per(g){
 const n=g.length,N=1<<n,d=Array(N).fill(0n),p=new Uint8Array(N);d[0]=1n;
 for(let m=1;m<N;m++)p[m]=1+p[m&(m-1)];
 for(let m=0;m<N-1;m++)if(d[m])for(let k=(N-1)^m;k;k&=k-1){const b=k&-k,j=31-Math.clz32(b);d[m|b]+=d[m]*g[p[m]][j];}
 return d[N-1];
}
function test(a,b){
 const n=a.length,V=[];
 for(let i=0;i<n;i++){
  V.push(Array.from({length:n},(_,j)=>BigInt(+(i===j))));
  V.push(Array.from({length:n},(_,j)=>j===(i+1)%n?a[i]:j===(i+n-1)%n?b[i]:0n));
 }
 const A=V.map(v=>V.map(w=>v.reduce((s,x,j)=>s+x*w[j],0n)));
 const G=a.map((_,i)=>a.map((_,j)=>A[2*i][2*j]*A[2*i+1][2*j+1]+A[2*i][2*j+1]*A[2*i+1][2*j]));
 const x=per(A),y=per(G),K=1n<<BigInt(n/2);
 if(x<K*y)throw Error("inequality");
 return x===K*y&&y>0n;
}
let checked=0,equality=0,z=20261212;
function rnd(){z=(Math.imul(z,1664525)+1013904223)>>>0;return BigInt((z>>>16)%7-3);}
for(const [n,k] of [[4,400],[6,120],[8,25]]){
 for(let i=0;i<k;i++){const a=Array.from({length:n},rnd),b=Array.from({length:n},rnd);equality+=+test(a,b);checked++;}
 const a=Array.from({length:n},(_,i)=>BigInt(i%2)),b=a.map(x=>1n-x);
 if(!test(a,b))throw Error("alternating equality");
 equality++;checked++;
}
if(!test([1n,1n,1n,1n],[1n,1n,-1n,-1n]))throw Error("square phase equality");
console.log({checked:checked+1,equality:equality+1});
```
