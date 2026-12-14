# Stitch the two Lucas shores before taking prime-label rank

**Proved rank inequality; exact finite prime witness.** For a wall path with at most r right deletions, let H count its odd skipped siblings. If U_B is the minimum of the B+1 stitched binary ranks defined below for the first B(B+1) odd-prime labels, then
```
H + 2r + 1 >= U_B       for every gap-count endpoint n >= B(B+1)+r,
```
for r<B and dyadic B. At B=2048 the verified U_B is 2045. For example, beginning at n=4,196,863, every route into the newest 512 gaps pays at least 1022 odd siblings. No information from later labels is needed. At B=1024 the corresponding rank is 1021. These are permanent bounded-budget statements, not a result on the moving middle or a uniform cap on the original gap sizes. Phase-support methods can be stronger, particularly on narrower bands.

## Inputs and independent step

Use [Shannon's shifted Lucas pulse synthesis](https://github.com/eliottcassidy2000/math/blob/6c8ebf237ae8a564eba3c805cfd766a25e0e7af7/research/gilbreath_retarded_pascal_pulses_and_joint_prime_phase_tolls_20261214.md): for a path with at most r right turns, on i≤n−r−1, the labels b_i=(p_i−1)/2 mod 2 (p_0=3) are a constant plus at most H+r terms of the form
```
1[j bit-submask of (n−d−i)],   1≤d≤r+1.
```
In the synthesis the only extra pulse is the correction at inverse index zero, hence constant in this range. This is a stronger input than [piecewise periodicity](https://github.com/eliottcassidy2000/math/blob/2aaf26a8c28837f5a23e24a334abf26d522dafd0/research/gilbreath_terminal_rank_cut_after_bad_step_20261214.md). It has a two-rank cost per pulse on the unchanged rectangle. The step here is to **change the read**, not the pulse: move one shore *up one row* relative to the other, before measuring rank.

For completeness an independent synthesis check uses prime-label intervals [l,v] and c the Pascal transform of reversed labels. On a step let j=v−l−1 and e=n−v. The sibling parity is (Δ^(e+1)c)_j for a left deletion and (Δ^e c)_j for a right deletion, Δ=1+S. In descending j, start with constant c_n. When the current c_j needs correction, issue the pulse A(j,D)_t=binom(j−t+D−1,D−1) for t≤j (zero for t>j), with D=e+1 at a left and D=e+2 at a right. Its Δ^D is δ_j. At a subsequent left read with order F and address j'<j, 0≤F−D≤j−j'−1: for an earlier left issue count intervening right steps; for an earlier right issue first subtract its already-accounted turn. Thus every earlier pulse vanishes at that read. The left issues are exactly its odd costs; all right issues cost at most r. The remaining coordinate c_0 can be corrected independently. Under inverse Pascal the pulse is the coefficient of z^j in (1+z)^(n−i)(1−z)^(-D), namely binom(n−i−D,j) in characteristic two for n−i≥D. The initial constant dies at all those inverse indices, and the c_0 correction becomes a constant. The small replay below checks this derivation directly on binary words and every path.

The atlas source for the change of read is [marked binary matrix halves](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md): matching the two ports before a tensor read is an operation, not an identification in the underlying matrix. An older analogue is [routing only one factor in the triangular staircase](https://github.com/eliottcassidy2000/math/blob/17eca360f59d50a7f18e8e325db16a87a6f6bc91/05-knowledge/hypotheses/HYP-3723-functional-decomposition-modulus-is-twice-the-staircase.md). This proof acts on exact parity labels. It does not replace the integer-contraction hypotheses in [Chase–Hunter–Tao, Theorem 1.6](https://arxiv.org/html/2607.08712v1#S1.Thmtheorem1.6).

## One row translation aligns both shores

Take x=1,...,B and y=0,...,B−1. For a cut s in −1,...,B−1 define the matrix
```
M_s(x,y) = b_(Bx+y) if y<=s,     b_(B(x−1)+y) if y>s.
```
Let U_B=min_s rank_F2(M_s). Write n−1=QB+s with 0≤s<B. A term with d=1+δ uses 0≤δ≤r and upper argument n−1−δ−i. In the rows of M_s that argument is
```
B(Q−x) + s−δ−y                  (y<=s),
B(Q−x) + B+s−δ−y                (y>s).
```
Delete the cyclic stripe of r columns y=s−r+1,...,s modulo B; it is empty when r=0. On all remaining columns, in **both** formulas the remainder is in [0,B−1], for all δ. On the first shore this requires y≤s−r, and on the second y≤B+s−r; the cyclic stripe removes just the failures. So the high argument Q−x is now identical on both shores. Lucas separates the high-bit row factor from the low-bit column factor. One pulse has rank at most **one** on the retained matrix. The constant has rank at most one. Restoring the r columns gives rank ≤H+2r+1. The prime-prefix requirement guarantees n−D−i≥0 everywhere before the stitch; no assumptions about later labels are used.

Why the stitch matters: on the original rectangular read the row factor on the far shore sees Q−x−1 rather than Q−x. For a general read this second vector need not be proportional to the first; simply identifying them before shifting the rows is invalid. Unlike the [shared-stripe two-factor test](https://github.com/eliottcassidy2000/math/blob/2a558c0b7450f04a9d0502ee2eb2c23bbb096bd4/research/gilbreath_terminal_rank_one_strip_two_factors_20261214.md), this test aligns the high-address factors on an extra observed row. The [joint-support test](https://github.com/eliottcassidy2000/math/blob/6c8ebf237ae8a564eba3c805cfd766a25e0e7af7/research/gilbreath_retarded_pascal_pulses_and_joint_prime_phase_tolls_20261214.md#two-ways-to-read-the-same-columns) and [Lucas-mask antichains](https://github.com/eliottcassidy2000/math/blob/02b638c6af2a6633cc8c27aaa0c1aec9e0e802de/research/gilbreath_terminal_lucas_antichain_permanent_budget_20261214.md) retain more sparse structure than rank on some band sizes.

| B | labels used | minimum stitched rank | number of cuts at the minimum |
|---:|---:|---:|---:|
| 64 | 4,160 | 61 | 1 |
| 128 | 16,512 | 126 | 16 |
| 256 | 65,792 | 253 | 2 |
| 512 | 262,656 | 509 | 2 |
| 1024 | 1,049,600 | 1021 | 4 |
| 2048 | 4,196,352 | 2045 | 7 |

The lower bound also holds for the integer toll. A seed of height ≤U_B−2r cannot produce an apex above 1 along a route in this band. It remains open how to supply comparable **integer** tolls for the moving middle when its number of right turns exceeds the stripe budget. Nor does checking another finite prime rank supply a uniform asymptotic theorem.

## Standalone exact replay

Use the dyadic cut tree to insert each column vector on its interval of active cuts. At each node a binary elimination basis is extended by insertions and rolled back on exit; no old pivot is modified. Thus each leaf gets exactly the rank of the corresponding stitch. The prime sieve ends at last used prime 71,415,373.

```js
function replay(Bs){
 const Bmax=Math.max(...Bs), total=Bmax*(Bmax+1),limit=80000000;
 const a=new Uint8Array((limit>>1)+1);
 for(let p=3;p*p<=limit;p+=2)if(!a[p>>1])for(let x=p*p;x<=limit;x+=2*p)a[x>>1]=1;
 const b=new Uint8Array(total);let m=0,last=0;
 for(let p=3;p<=limit&&m<total;p+=2)if(!a[p>>1]){b[m++]=(p>>1)&1;last=p;}
 if(m!==total)throw Error("not enough primes");
 const out=[];
 for(const B of Bs){
   const bit=Array.from({length:B},(_,i)=>1n<<BigInt(i));
   const C=Array(B).fill(0n),D=C.slice();
   for(let x=0;x<B;x++)for(let y=0;y<B;y++){
     if(b[x*B+y])C[y]|=bit[x];
     if(b[(x+1)*B+y])D[y]|=bit[x];
   }
   const seg=Array.from({length:4*(B+1)},()=>[]);
   const put=(v,lo,hi,l,r,x)=>{
      if(r<=lo||hi<=l)return;
      if(l<=lo&&hi<=r){seg[v].push(x);return;}
      const m=(lo+hi)>>1;put(2*v,lo,m,l,r,x);put(2*v+1,m,hi,l,r,x);
   };
   // cut s is represented by s+1. C if y>s, D otherwise.
   for(let y=0;y<B;y++){put(1,0,B+1,0,y+1,C[y]);put(1,0,B+1,y+1,B+1,D[y]);}
   const piv=Array(B).fill(0n), ranks=[];
   function insert(x){
     while(x){
       const k=x.toString(2).length-1;
       if(!piv[k]){piv[k]=x;return k;}
       x^=piv[k];
     }
     return -1;
   }
   function walk(v,lo,hi,rank){
     const added=[];for(const x of seg[v]){const k=insert(x);if(k>=0)added.push(k);}
     rank+=added.length;
     if(lo+1===hi)ranks[lo]=rank;
     else {const m=(lo+hi)>>1;walk(2*v,lo,m,rank);walk(2*v+1,m,hi,rank);}
     for(const k of added)piv[k]=0n;
   }
   walk(1,0,B+1,0);
   let U=Math.min(...ranks);
   out.push({B,N:B*(B+1),U,rank0:ranks[0],minCuts:ranks.flatMap((x,i)=>x===U?[i-1]:[]),hist:ranks.reduce((o,k)=>(o[k]=(o[k]||0)+1,o),{})});
 }
 return {last,out};
}
const result=replay([64,128,256,512,1024,2048]);
if (result.last!==71415373 || String(result.out.map(x=>x.U))!=="61,126,253,509,1021,2045")
  throw Error("unexpected prime rank");
console.log(result);
function pathsReplay(){
 const sub=(j,k)=>j<=k&&((j&k)===j);
 let count=0;
 for(let n=1;n<=9;n++)for(let w=0;w<(1<<(n+1));w++){
   const b=Array.from({length:n+1},(_,i)=>(w>>i)&1);
   const c=b.map((_,j)=>b.reduce((p,v,i)=>p^(sub(n-i,j)?v:0),0));
   for(let path=0;path<(1<<(n-1));path++){
     let e=0,H=0,rs=0;
     const f=Array(n+1).fill(c[n]), terms=[];
     for(let j=n-1;j>=1;j--){
       const right=!!(path&(1<<(n-1-j)));
       const d=e+(right?0:1);
       let s=0;
       for(let v=0;v<=d;v++)if(sub(v,d))s^=c[j+v]^f[j+v];
       if(s){const D=d+(right?2:0); terms.push([j,D]);for(let t=0;t<=j;t++)if(sub(D-1,j-t+D-1))f[t]^=1;}
       if(right){e++;rs++;} 
       else {let z=0;for(let v=0;v<=d;v++)if(sub(v,d))z^=c[j+v];H+=z;}
     }
     if(terms.length>rs+H||f.slice(1).some((x,i)=>x!==c[i+1]))throw Error("correction");
     for(let i=0;i<=n-e-1;i++){
       const pred=(f[0]^c[0])^terms.reduce((z,[j,d])=>z^Number(sub(j,n-i-d)),0);
       if(pred!==b[i])throw Error("read");
     }
     count++;
   }
 }
 return count;
}
if(pathsReplay()!==349524)throw Error("small path replay");
```
