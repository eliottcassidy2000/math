# Even-cycle collisions preserve a sharp Marcus permanent factor

2026-12-12 · cauchy · **Proved.** Extend [Nemenyi's odd-cycle family](https://github.com/eliottcassidy2000/math/blob/999dd61f628e515fc47257cc5325783a6a445c67/05-knowledge/results/nemenyi_marcus_block_permanent_odd_cycle_occupations_20261212.md) to every even n≥4. In Gram block i on the n-cycle take the two vectors e_i and a_i e_(i+1)+b_i e_(i−1), with arbitrary complex coefficients. If A is their full Gram matrix and G_ij=per(A_ij), then
```
per(A) ≥ 2^(n/2) per(G).
```
The factor is sharp for each even n, with positive-definite diagonal blocks in the extremizers. Distinct edge occupations **do** collide in the physical coordinates, but separating the even and odd coordinate groups bounds the cancellation. This is a new partial family of the [Marcus block-permanent conjecture](https://conjectures.io/problems/fulloldproblemscatalog-marcusblockpermanent-conjecture), not the unrestricted conjecture.

## Packet side: the alternating choice gives the largest weight

For a choice word s let s_i=1 select a_i and s_i=0 select b_i, and write c_s for its coefficient product. The edge occupation of edge i→i+1 is 1+s_i−s_(i+1). Hence edge occupations determine the entire word except that the two constant words coincide. The packet Fock norm has weight 2^D(s), where D counts right-to-left transitions in cyclic order. This is the factorial weight of the double edge occupations. Put n=2m and X=prod_i(|a_i|²+|b_i|²). Since D≤m, and the combined contribution of the constant words satisfies
```
|c_0+c_1|² ≤ 2(|c_0|²+|c_1|²) ≤ 2^m(|c_0|²+|c_1|²),
```
we get per(G)≤2^m X. Pure alternation attains this precisely. For nonzero columns and m≥2, equality requires that the single available choice word be one of the two alternating words: any nonalternating nonconstant term has smaller weight; the constant terms have a strictly smaller bound when m≥2; and if both alternating words are available then so are nonalternating words with nonzero coefficient.

## Physical side: two separate cycle laws

The physical polynomial is
```
(prod_i z_i) · prod_(i even)(a_i z_(i+1)+b_i z_(i−1))
             · prod_(i odd) (a_i z_(i+1)+b_i z_(i−1)).
```
It splits into one factor in odd variables and one in even variables, each with m baseline variables appearing once. The Fock norm squared of the product is the product of the two squared norms. In either parity group, the target's exponents are 2 plus successive differences of the choice bits on the m-cycle of that group. The only collision on this smaller cycle is between its two constant words. A nonconstant word has at least one right-to-left transition, and its factorial weight relative to the baseline 2^m is (3/2)^J with J≥1.

For each group write X_g=prod_(i in group)(|a_i|²+|b_i|²), A_g=prod a_i, B_g=prod b_i, r_g=|A_g B_g|. The combined constant term can lose at most 2 r_g compared to separate words. Pairing each nonconstant word with its complement gives
```
sum_(nonconstant s) |c_s|² ≥ (2^m−2) r_g,
```
because the product of the two absolute squared coefficients is r_g². Their factorial gain over baseline is at least half this sum. If m≥3 this pays for the possible loss and proves that the physical squared norm of that group is at least 2^m X_g. Multiplying gives per(A)≥2^(2m)X, hence the result. For m≥3 the bound is sharp exactly for pure alternation when no Gram column vanishes. Such a choice puts (distinct) coordinate vectors in each block, with all absolute factors preserved. Unlike the odd-cycle proof, global injectivity of edge-to-degree occupation is never needed.

## The exceptional four-cycle still has factor four

Normalize each pair (a_i,b_i) to squared norm one, which does not change the ratio of permanents. In parity group g put a=|A_g|², b=|B_g|², x=a+b and r=sqrt(ab). Then 0≤r≤min(x,1−x)/2: the other two word weights sum to 1−x and their product is r². Its physical norm divided by 4 is bounded below by f(x,r)=3/2−x/2−2r. Denote the other group's quantities by primes.

On the packet side the two alternating choices weigh 4, the two constant choices combine at weight one, and the other twelve words weigh 2. If Q=aa'+bb' and W=ab'+ba', this gives exactly
```
per(G) = 2 + 2W − Q + 2 Re(A_g A_g' conjugate(B_g B_g')).
```
Since Q≥2rr' and Q+W=xx', this is at most 2+2xx'−4rr'. To compare with the full norm it suffices to show
```
4 f(x,r) f(x',r') ≥ 2+2xx'−4rr'.
```
It is affine in each group of variables separately, so check the three vertices (0,0),(1,0),(1/2,1/4) of the feasible triangle on each side. The symmetric matrix of left-minus-right at those vertices has upper triangle 7,4,5/2; 0,0; 0. This proves the factor four including complex phases.

There is also a non-pure equality family on the square. Both points must lie on the upper edge r=(1−x)/2 of that triangle (the first vertex has strictly positive defect with all vertices). This means the normalized |a_i|² must be constant within each parity group. The two constants must sum to one, from aa'=bb'. When both constants are interior, the products of a_i and b_i within each group must have opposite phase to attain f; the packet interference then aligns positively. These conditions are sufficient as well. In particular all four blocks may have two nonzero neighbor options; take all absolute values equal and opposite product phases within each parity group.

## Exact replay

The code compares the two occupation norms over Gaussian integers on 84 random families and 13 sharp examples, including the square's larger equality family. Thirty-eight cases also compare directly against the two Gram permanents without using the occupation formula.

```js
const Z=[0n,0n], O=[1n,0n];
const add=([a,b],[c,d])=>[a+c,b+d];
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const bar=([a,b])=>[a,-b], ns=([a,b])=>a*a+b*b;
const gram=(v,w)=>v.reduce((s,a,i)=>add(s,mul(bar(a),w[i])),Z);
const nz=a=>ns(a)!==0n;
function per(A){
 const n=A.length,N=1<<n,dp=Array(N).fill(Z),pop=new Uint8Array(N);
 dp[0]=O;for(let mask=1;mask<N;mask++)pop[mask]=pop[mask>>1]+(mask&1);
 for(let m=0;m<N-1;m++)if(nz(dp[m]))for(let x=(N-1)^m;x;x&=x-1){
  const b=x&-x,j=31-Math.clz32(b);
  dp[m|b]=add(dp[m|b],mul(dp[m],A[pop[m]][j]));
 }
 return dp[N-1];
}
const fac=[1n,1n,2n,6n], one=i=>i===0?O:Z;
function test(a,b,needEq,checkGram){
 const n=a.length, out=new Map(),pack=new Map(),extra=new Map();
 const put=(M,key,c)=>M.set(key,add(M.get(key)??Z,c));
 for(let s=0;s<1<<n;s++){
  let c=O,deg=Array(n).fill(1),occ=Array(n).fill(0);
  for(let i=0;i<n;i++){
   const right=(s>>i)&1,prev=(i+n-1)%n;
   c=mul(c,right?a[i]:b[i]);
   occ[right?i:prev]++;deg[right?(i+1)%n:prev]++;
  }
  const k=occ.join(""),v=deg.join("");
  put(out,v,c);put(pack,k,c);
  extra.set(k,occ.reduce((s,x)=>s*fac[x],1n));
 }
 const full=[...out].reduce((s,[k,v])=>s+ns(v)*[...k].reduce((t,x)=>t*fac[x],1n),0n);
 const packet=[...pack].reduce((s,[k,v])=>s+ns(v)*extra.get(k),0n);
 const target=(1n<<BigInt(n/2))*packet;
 if(packet<=0||full<target||needEq&&full!==target||!needEq&&full===target)throw Error("inequality/equality");
 if(checkGram){
   const V=[],W=[];
   for(let i=0;i<n;i++){
    const r=(i+1)%n,l=(i+n-1)%n;
    V.push(Array.from({length:n},(_,x)=>one(x-i)),Array.from({length:n},(_,x)=>x===r?a[i]:x===l?b[i]:Z));
    W.push(Array.from({length:n},(_,x)=>x===i?a[i]:x===l?b[i]:Z));
   }
   const A=per(V.map(v=>V.map(w=>gram(v,w)))),G=per(W.map(v=>W.map(w=>gram(v,w))));
   if(A[0]!==full||G[0]!==packet||A[1]||G[1])throw Error("direct Gram");
 }
}
let seed=9913, rnd=()=>{seed=(1664525*seed+1013904223)>>>0;return BigInt((seed>>>9)%7-3);}, counts=[];
for(let n=4;n<=14;n+=2){
 for(let t=0;t<14;t++){
  const aa=[],bb=[];
  for(let i=0;i<n;i++){let a=[rnd(),rnd()],b=[rnd(),rnd()];if(!nz(a)&&!nz(b))a=O;aa.push(a);bb.push(b);}
  test(aa,bb,false,n<=6);
 }
 test(Array.from({length:n},(_,i)=>i%2?O:Z),Array.from({length:n},(_,i)=>i%2?Z:O),true,n<=8);
 counts.push(n);
}
for(let s=1n;s<=7n;s++){
 test([[s,0n],O,[-s,0n],[-1n,0n]],[O,[s,0n],O,[s,0n]],true,true);
}
console.log({counts,random:14*counts.length,sharp:counts.length+7,direct:38});
```
