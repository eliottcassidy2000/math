# The exact new module bit modulo 64 counts cycles of length 3 modulo 4

Use the [matched-pair exterior theorem](https://github.com/eliottcassidy2000/math/blob/192fb8603bdc5568a4b368ca8b36598df80c8ddf/research/tournament-module-exact-universal-weighted-path-cover-profile.md) and its positive odd-cycle contraction, from the [Grinberg–Stanley expansion](https://arxiv.org/abs/2307.05569). Two modules of the same size give equal Hamilton-path counts in **all** marked exteriors modulo 64 precisely when these three readings agree:

1. Internal Hamilton count modulo 64.
2. Unordered two-path cover count modulo 32 (equivalently the marked directed triangle, given the first count).
3. Parity of the number of directed cycles with lengths 3, 7, 11, …, including spanning ones.

The third reading is the **only** new reading after the first two, and is invisible to every exterior with at most three outside vertices. A four-outside matched-pair exterior reads it. For some seven-vertex modules the two old readings agree but the new bit differs; no such fixed-size pair exists on at most six vertices in the labeled census. There is also an eight-vertex pair whose two old readings agree **over the integers**.

## Proof: switch from covers to integer evaluations

Write P(z)=Σ_C 2^|C| z^(n−2s(C)), where C is a disjoint odd-cycle packing and s(C)=Σ_(c∈C)(length(c)−1)/2. The weighted j-cover read is (j−1)! times the j-th forward difference at 0 of P. Because (i−1)! divides (j−1)! for i≤j, replacing the reads in order with (j−1)!P(j) is a unit-triangular integer transformation; P(0)=0. No modular division is needed. At modulo 64, weights j!(j−1)! for j≥5 vanish, so only j≤4 matter. For comparison write Δ for the difference between two equal-size modules.

The first two reads are P(1) and P(2). The third is 2P(3). Since 9^(-1)≡1−8 mod 32,

    2ΔP(3) ≡ 2·3^n ΔP(1) − 16·3^n Δ Σ_C 2^|C| s(C)  (mod 64).

Modulo 4 in the sum, packings with at least two cycles disappear, and the empty packing has s=0. A single cycle contributes twice an odd number exactly when its length is 3 mod 4. Thus, with the first read equal, the third difference is precisely 32 times the difference in the stated cycle parity. The formula also proves why this contribution vanishes at mod 32.

It remains to rule out an independent fourth read, 6ΔP(4). For a fixed n, the leading coefficient cancels, all remaining coefficient differences are even, and all exponents have parity n. For even n the least possible exponent is 2, and 6·4² times any even coefficient is divisible by 64. For odd n only degree 1 can contribute; ΔP(2) mod 16 equals twice its coefficient difference since degree 3 and higher have even coefficients. Equality of the second read therefore makes that degree-1 coefficient divisible by 8, which makes its contribution to 6ΔP(4) divisible by 64 too.

## Next modulus: even and odd sizes split at 128

The same evaluation change of basis gives a complete description one step higher without presupposing a new witness. At mod 128 only j≤5 need checking. The fifth evaluation, 24P(5), is redundant once P(1) agrees: all exponents have the same parity, 5²≡1 mod 8, and every difference coefficient is even. After removing a constant multiple of ΔP(1), the remaining difference has factors 24, 8 and 2.

For even n, equality of P(2) forces the degree-2 coefficient difference to be divisible by 8 (reduce ΔP(2) mod 32). This kills the only possible term of 6ΔP(4) mod 128. Thus for **all equal even sizes**, P(1) mod 128, P(2) mod 128 and P(3) mod 64 already determine every exterior count. The eight-vertex pair above still separates the third reading.

For odd n, the fourth read 6P(4) mod 128 reduces exactly to **48 times the number of spanning directed cycles**: the degree-1 term can only come from one spanning cycle, of weight 2, and all higher degrees disappear in a difference mod 128 (the common leading term cancels). Consequently a complete bank at equal odd size is the same first three evaluations plus the spanning cycle count mod 8. The first two evaluations already fix it mod 4, so this is at most one further bit. The bit is genuinely independent, first at **nine** vertices.

In odd sizes at most seven, the difference polynomial has possible exponents only 5,3,1 (the leading term cancels). Write its coefficients as A,B,C. The first three equalities imply
```
A+B+C = 0 mod 128,
5A+B = 0 mod 64,       from ΔP(2)−2ΔP(1)=6(5A+B),
10A+B = 0 mod 8,       from ΔP(3)−3ΔP(1)=24(10A+B).
```
Thus A≡0 mod 8, and C≡4A≡0 mod 16. The fourth read therefore cannot split smaller odd sizes; the even-size result already rules out the remaining sizes below nine.

On nine vertices take masks 54967173361 and 42652221848 in the same bit convention. Their ordered lists of the first four matched observer counts mod 128 are respectively (87,71,51,15) and (87,71,51,79). Their exact spanning directed-cycle counts are 0 and 52. The earlier equality and the four-read theorem show that **six outside vertices are necessary and sufficient** for this pair.

## Exact pairs and exhaustive small check

The labels use lexicographic upper-triangular edges, with bit 1 meaning i→j for i<j.

| Size, mask | Internal paths | Two-cover count | 3 mod 4 cycle count | Marked triangle | Four-outside matched observer |
|---|---:|---:|---:|---:|---:|
| 7, 1375747 | 129 | 639 | 23 | 1665 | 25653 |
| 7, 1054725 | 1 | 63 | 0 | 129 | 4885 |
| 8, 169917441 | 345 | 2475 | 67 | 5985 | 112665 |
| 8, 125966360 | 345 | 2475 | 70 | 5985 | 111225 |

The last column differs by 32 mod 64 in both pairs. This is a sharper small witness than the [nine-vertex padded construction](https://github.com/eliottcassidy2000/math/blob/fc090ad723426b5fd87e67bd0a18001082521c87/research/hardy-tournament-module-two-probes-mod32-third-forever-mod64.md). The size-seven minimum is for modular equality of the first two reads; no minimum size is asserted for their exact equality.

```js
function profile(n,z){
 const N=1<<n,all=N-1, adj=new Uint16Array(n),end=new Uint16Array(N*n),H=new Uint16Array(N), V=new Uint32Array(N);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  if(z&1)adj[j]|=1<<i;else adj[i]|=1<<j;z>>=1;
 }
 for(let s=1;s<N;s++)for(let a=s;a;a&=a-1){
  const bit=a&-a,v=31-Math.clz32(bit),t=s^bit;
  let h=t?0:1;
  for(let b=t&adj[v];b;b&=b-1)h+=end[t*n+31-Math.clz32(b&-b)];
  end[s*n+v]=h;H[s]+=h;
 }
 for(let s=1;s<N;s++){
  const root=s&-s;
  for(let t=(s-1)&s;t;t=(t-1)&s)if(t&root)V[s]+=H[t]*H[s^t];
 }
 let W=0;
 for(let t=(all-1)&all;t;t=(t-1)&all)if(t&1)W+=H[t]*V[all^t];
 return [H[all],V[all],W];
}
function make(n,z){
 const A=Array.from({length:n},()=>new Uint8Array(n));for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){A[i][j]=z&1;A[j][i]=1-(z&1);z=Math.floor(z/2);}return A;
}
function cycles(A){
 const n=A.length,L=new Uint32Array(n+1);
 for(let s=0;s<n;s++){
  function go(v,S,k){if(k>=3&&(k&1)&&A[v][s])L[k]++;
    for(let j=s+1;j<n;j++)if(!(S&(1<<j))&&A[v][j])go(j,S|(1<<j),k+1);
  }go(s,1<<s,1);
 }
 return [...L];
}
function outside(A,r){
 const n=A.length,N=n+2*(r-1),B=Array.from({length:N},(_,i)=>Uint8Array.from({length:N},(_,j)=>i<n&&j<n?A[i][j]:0));
 const dir=(i,j)=>{B[i][j]=1;B[j][i]=0;};
 for(let i=0;i<r-1;i++){
  const o=n+i,a=n+r-1+i;
  for(let v=0;v<n;v++){dir(v,o);dir(a,v);}
  for(let j=0;j<r-1;j++){if(i===j)dir(o,n+r-1+j);else dir(n+r-1+j,o);}
  for(let j=i+1;j<r-1;j++){dir(o,n+j);dir(a,n+r-1+j);}
 }
 return B;
}
function H(A){
 const n=A.length,N=1<<n,D=new Uint32Array(N*n);
 for(let s=1;s<N;s++)for(let v=0;v<n;v++)if(s&(1<<v)){
  const t=s^(1<<v);if(!t)D[s*n+v]=1;
  else for(let u=0;u<n;u++)if((t&(1<<u))&&A[u][v])D[s*n+v]=(D[s*n+v]+D[t*n+u])%4294967296;
 }
 return D.slice((N-1)*n).reduce((a,b)=>a+b,0);
}
for(let n=1;n<=6;n++){
 const seen=new Map();
 for(let z=0;z<2**(n*(n-1)/2);z++){
  const [h,b,c]=profile(n,z),key=(h%64)+":"+(b%32),t=c%16;
  if(seen.has(key)&&seen.get(key)!==t)throw Error("smaller witness");
  seen.set(key,t);
 }
}
const expected=[[129,639,23,1665,25653],[1,63,0,129,4885],
                [345,2475,67,5985,112665],[345,2475,70,5985,111225]];
[[7,1375747],[7,1054725],[8,169917441],[8,125966360]].forEach(([n,z],i)=>{
 const A=make(n,z), [h,b]=profile(n,z), L=cycles(A);
 const v=[h,b,L.reduce((s,x,k)=>k%4===3?s+x:s,0),H(outside(A,2)),H(outside(A,3))];
 if(v.join()!==expected[i].join())throw Error("direct witness");
});
const nine=[54967173361,42652221848].map(z=>{
 const A=make(9,z);
 return [cycles(A)[9],...[1,2,3,4].map(r=>H(outside(A,r))%128)];
});
if(JSON.stringify(nine)!=="[[0,87,71,51,15],[52,87,71,51,79]]")throw Error("mod128 witness");
```

This distinguishes module substitutions, not Rule 30's center column or Gilbreath's leading edge.
