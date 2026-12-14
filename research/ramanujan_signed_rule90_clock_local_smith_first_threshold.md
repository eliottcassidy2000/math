# Smith torsion of the signed Rule 90 clock

The [Gilbreath–Chan–Pak rank dictionary](https://github.com/eliottcassidy2000/math/blob/5a6d98da8dbb4f78079d4af851171797c77ca585/research/ramanujan_chan_pak_rule90_integer_lift_signed_clock_rank.md) compares two normalized dyadic transfers which coincide mod 2. There is an exact integral distinction: the single-edge lift has a torsion-free cokernel, while the midpoint lift has a torsion factor for each nontrivial permutation cycle. More generally at an odd prime all local torsion has a binomial presentation, and the first split of its invariant factors is explicit.

## Exact integral dyadic pair

On an m-clock let S be the cyclic shift. The cokernel of 1−S^D is free of rank gcd(m,D) by the relations identifying coordinates within each permutation cycle. Put g=gcd(m,D/2), L=m/g. Each cycle for S^(D/2) contributes Z[t]/((1+t)^L−1,t²) to the cokernel of the squared midpoint lift. Its additive group is Z ⊕ Z/L, since the only nonzero exponent below two in (1+t)^L−1 is Lt. The full cokernel is therefore Z^g ⊕ (Z/L)^g, with Z/1 trivial. The change in *free* rank explains the rank gain on the D-clock in odd characteristic; the new torsion explains the rank loss on the p-clock in characteristic p. The same normalized transfer, not the unweighted path count, is being compared in both cases.

## Local binomial presentation for all signed bit factors

Write m=p^v u for odd p with p∤u, and extend Z_p unramified so all u-th roots split. This preserves the p-valuations of Smith factors. In the factor at a Teichmüller root ζ of order dividing u write X=ζ(1+t). The clock factor becomes (1+t)^(p^v)−1: the other factor in the original m-power relation is a unit here because u is a unit. If ζ^w≠1 then 1−X^w is a unit on this factor. If ζ^w=1, then 1−X^w is t times a unit, because the normalized weights w are powers of two and p is odd. Thus with c the number of weights divisible by the order of ζ, its cokernel is trivial for c=0; for c≥1 it is the additive module
`O[t]/(t^c, (1+t)^(p^v)−1)`
over the unramified integer ring O. There is one free generator, the constant, plus a lower triangular binomial Toeplitz presentation of size c−1 on t,…,t^(c−1): entry (i,j) below/on the diagonal is binomial(p^v,i−j+1). In particular its total torsion length is v(c−1), and the number of nonunit torsion factors is min(c,p^v)−1. The second statement follows because modulo p the relation is t^(p^v). Aggregate over geometric roots; the multiplicities of p-valuations descend unchanged. This is a local module computation, not a global shtuka or a descent construction.

**First Smith split.** For v≥1 and c≤p, all c−1 torsion factors have valuation v: use binomial(p^v,j)=(p^v/j)binomial(p^v−1,j−1), and the latter is a unit for j<p by reducing the product mod p. The divided triangle has unit diagonal. At c=p+1, the single lower-left entry binomial(p^v,p) has valuation v−1 (also for v=1). Divide by p^(v−1); the matrix becomes pA plus a unit in that corner, with A lower triangular and unit diagonal. Left multiply by A⁻¹; its last column is supported only in its last coordinate, so the corner remains a unit there. The resulting corner block has a unit factor and determinant p², while all other entries give p. Scaling back gives valuations
`v−1, v (p−2 times), v+1`.
The case v=0 has no p-torsion at all. For example c=4 at p=3 and m=9 gives 3,9,27, although the unsplit length prediction alone also permits 9,9,9. The [Young-mask odd torsion](https://github.com/eliottcassidy2000/math/blob/5bd2703a960c7b007fd2e206fd06feb589584e75/research/fermat_pascal_mobius_disk_angle_and_young_odd_torsion_20261214.md) is a useful separate comparison: here the torsion comes from repeated difference factors on a cycle, not the geometry of a disk cut.

Replay: modular Smith elimination for 848 binomial presentations through the first split.

```js

const mod=(x,m)=>(x%m+m)%m;
function choose(n,k){let a=1n;n=BigInt(n);for(let i=1n;i<=BigInt(k);i++)a=a*(n-i+1n)/i;return a;}
function inv(a,p){let x=1n,y=0n,b=p;while(b){let q=a/b;[x,y]=[y,x-q*y];[a,b]=[b,a-q*b];}if(a!==1n)throw Error("not unit");return x;}
function vals(A,p,K){
 p=BigInt(p);const m=p**BigInt(K),n=A.length,ret=[];
 const v=x=>{let a=0;if(!x)return K;while(!(x%p)){a++;x/=p;}return a;};
 A=A.map(R=>R.map(x=>mod(x,m)));
 for(let t=0;t<n;t++){let w=K,jj=-1,ii=-1;
  for(let i=t;i<n;i++)for(let j=t;j<n;j++){let k=v(A[i][j]);if(k<w){w=k;ii=i;jj=j;}}
  ret.push(w);if(w===K)continue;
  [A[t],A[ii]]=[A[ii],A[t]];for(const R of A)[R[t],R[jj]]=[R[jj],R[t]];
  const d=p**BigInt(w),u=inv(A[t][t]/d,m/d);
  for(let i=t+1;i<n;i++){const c=mod(A[i][t]/d*u,m/d);for(let j=t;j<n;j++)A[i][j]=mod(A[i][j]-c*A[t][j],m);}
 }return ret;
}
let n=0;
for(let p of [3,5,7,11,13,17,19,23])for(let v=1;v<=8;v++)for(let c=1;c<=p+1;c++){
 let A=Array.from({length:c-1},(_,i)=>Array.from({length:c-1},(_,j)=>i<j?0n:choose(BigInt(p)**BigInt(v),i-j+1)));
 let a=vals(A,p,v+4),want=Array(c-1).fill(v);
 if(c===p+1){want[0]=v-1;want[p-1]=v+1;}
 if(String(a)!==String(want))throw Error(JSON.stringify({p,v,c,a,want}));n++;
}
console.log(n);

```
