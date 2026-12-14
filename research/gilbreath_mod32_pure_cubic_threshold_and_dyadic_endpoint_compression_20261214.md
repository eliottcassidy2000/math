# At the third signed bit, thinning changes what can be hidden

Start with the [named mod-16 ledger](https://github.com/eliottcassidy2000/math/blob/839c28ac6f3d65d9ca059fccc872d100f338e4ca/research/gilbreath_dyadic_wall_mod_sixteen_joint_gate_certificates_20261214.md) and the [Collatz–Pascal / single-board atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/2f13166b1cb30169e163d92a79fb237efd579c96/cards/marked-ray-escape/collatz-pascal-conjugacy-and-single-board-odd-clock-test.md). The mod-3 interaction rank at depth 127 and the new mod-32 obstruction are different assertions: one concerns a linear span over an odd field, the other what can hide in a fixed physical comparison box.

Use the flat path chart with even gauged source 2w. Write C(n,j)=0 outside the ordinary binomial range. For gates (a_1,j_1),…,(a_k,j_k) in increasing backward layers, the squarefree coefficient of their switch product is exactly
```
2(-2)^k C(a_1,j_1) [product of C(a_i-a_(i-1),j_i-j_(i-1))] S_(a_k,j_k),
S_(a,j) = sum_i C(N-a,i-j) w_i.
```
This is obtained by selecting the marked factor at each chosen gate on a path. Thus modulo 32 only up to triple terms survive. Call a triple *pure* if, with all other gates fixed flat, its eight settings give the flat answer except that switching all three adds 16. This definition is about the uncarried signed residue; it excludes cubic bits manufactured by carries of smaller nonzero terms.

## Full layers: explicit pure cubes

Three gates at depth 11 already suffice with a weighted source. Let g=(1,0), h=(4,1), l=(10,3), and take w_0=90,w_1=-21,w_3=1. The suffixes at g,h are zero, and the suffix at l is 1. At l the prefix is C(10,3)=120; the two pair weights into l are C(9,3)=84 and C(4,1)C(6,2)=60. After multiplication by -4 or 8 respectively these vanish modulo 32. The triple weight before -16 is 1·3·15·1, odd. The eight values are 16 on seven settings and 0 on the all-switched setting. More generally those three gates work at any N≥11 by taking w_1=-C(N-4,2), w_0=-(N-1)w_1-C(N-1,3).

A single marked unit first works at depth 13. Here are fixtures (all sources are in the flat gauge):
```
N     gates                           w_i=1 at i    flat mod32
13    (1,0),(4,1),(10,7)             7              8
27    (1,0),(8,1),(14,7)             7              28
127   (1,0),(4,3),(17,3)             15             30
```
The 127 fixture works for every N=2^s-1, s≥5. The lower weights with latest gate l vanish through constants C(17,3)=680, C(16,3)=560 and C(4,3)=4. The earlier suffixes C(N-1,15) and C(N-4,12) have valuations 4 and 2 by binary borrowing; C(N-17,12) is odd by Lucas. This supplies an infinite family, not only depth 127.

Exact small-depth check (also proves the claimed minima). For an odd triple coefficient, odd path factors and odd last suffix are necessary. In particular the last gate needs prefix divisible by 8, the pair from first to last needs bridge divisible by 4, and the middle prefix must be divisible by 4 (its bridge to the last is odd). Those three tests rule out every weighted source below depth 11. In the single-source search, then check the two earlier suffixes and the middle linear term. Rows of Pascal residues modulo 8 suffice.
```js
function find(N, one) {
 const P=[];
 for(let r=0;r<=N;r++){P[r]=[1];for(let j=1;j<=r;j++)
  P[r][j]=((P[r-1]?.[j-1]??0)+(P[r-1]?.[j]??0))&7;}
 const c=(r,j)=>P[r]?.[j]??0;
 for(let a=0;a<N;a++)for(let b=a+1;b<N;b++)for(let d=b+1;d<N;d++)
 for(let j=0;j<=a;j++)if(c(a,j)&1)
 for(let k=j;k<=j+b-a;k++)if((c(b-a,k-j)&1)&&!(c(b,k)&3))
 for(let l=k;l<=k+d-b;l++)if((c(d-b,l-k)&1)&&!(c(d-a,l-j)&3)&&!c(d,l)){
  if(!one)return [[a,j],[b,k],[d,l]];
  for(let i=l;i<=l+N-d;i++)if((c(N-d,i-l)&1)&&!c(N-a,i-j)
      &&!(c(N-b,i-k)&3)&&!((c(b,k)*c(N-b,i-k))&7))
   return [[[a,j],[b,k],[d,l]],i];
 }
}
for(let n=0;n<=13;n++){
 if(Boolean(find(n,false))!==(n>=11))throw Error("weighted minimum");
 if(Boolean(find(n,true))!==(n===13))throw Error("single-source minimum");
}
```

## Dyadic layers: every leading higher-order chain exposes its endpoints

Instead impose the minimal dyadic bank: N=2^s-1 and a=N-2^r. If a chain of gates is odd before its factor 2(-2)^k, then for every consecutive pair its displacement is a submask of the intervening layer gap (Lucas). The gap for r>u is 2^r-2^u, a consecutive block of 1s. Those block masks are disjoint as the chain advances, so the sum of the displacements is a disjoint union of bits. It is therefore a submask of the full endpoint gap. The leading coefficient of the endpoint **pair** is odd, because it keeps the same prefix and the same sourced suffix. Moreover, for any proposed intermediate dyadic layer the only admissible intermediate address is the first address plus the restriction of the total displacement to the preceding block of gap bits. This gives an exact factorization of leading support into endpoint pairs and optional gates along one specified address per layer.

Consequently a pure third-order effect is **impossible** in that bank, at 127 and every other depth in it. This remains true after fixing other switches arbitrarily: such fixing can only change the pair coefficient by multiples of 16, so it cannot cancel its 8 modulo 16. More generally at precision 2^(k+2), a k-fold interaction odd at its first possible bit cannot make an isolated pure k-cube in the bank for any k≥3. Its endpoints are visible already modulo 16. The support proof applies to any choice of layers for which the intervening gap masks are pairwise disjoint.

This is a carry distinction inside the Pascal bridge. Rule 90 models certain parity routes, and the full dyadic bank retains the needed mod-2 span, but the unthinned board can create comparison interactions that thinning provably erases. The leading endpoint-pair property can guide a readout of the thinned board, not a readout of arbitrary prime signs. The pure cubic examples are frozen boards, not consecutive-prime realizations or a result at the prime-2 wall. The separate Collatz common-endpoint cube is governed by 3-adic divisibility, not this binary no-carry test.
