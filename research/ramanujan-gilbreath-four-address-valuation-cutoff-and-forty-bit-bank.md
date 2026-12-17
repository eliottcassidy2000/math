# Four last addresses: full guards stop at 25, five omissions extend to 40

The [uniform full-guard construction through 24](https://github.com/eliottcassidy2000/math/blob/fa11824987ff1c8d733c4b0e77c3173deefc1330/research/heraclitus-gilbreath-distinct-four-addresses-through-24-and-fault-ceiling.md) uses factors 4j+c for four reports c=1,2,3,4, with j=0,…,M−1 in increasing-factor order. Its exact endpoint is **25 bits**: all six pair projections separate at 25, but the c=2 and c=4 pair has an exact integer collision at 26. No choice of modulus can repair the full-guard bank once that collision is present.

Dropping just these five (c,j) entries, and keeping every other factor, makes all six projections injective at **40 bits**:
    
    (1,4), (3,1), (4,3), (4,11), (2,7).

The c=1 row always has factor 1 at j=0; that inactive entry is not counted as a guard change. The test proves correction of one wrong report at four distinct addresses, which is optimal by the [three-read distinct-address obstruction](https://github.com/eliottcassidy2000/math/blob/eaa9bc94042869e818ac8ec9045962560252e016/research/gilbreath-mask-adaptive-three-reads-with-distinct-addresses.md). A common modulus 1+4^40·40! is sufficient, since every report is smaller. This is not a claim of least modulus or maximal possible guarded width. Truncating the construction to any prefix of the increasing-factor locations preserves all pair injections.

## A short certificate rather than 2^40 mask pairs

For each pair of reports, take the matrix of prime valuations, with separate rows indexed by (report, prime). An integer collision would give a nonzero vector in {−1,0,1}^M in its kernel, by subtracting the two masks. Row reduction modulo 1009 is enough to exclude that vector if its modular kernel contains no nonzero ternary vectors. Enumerate ternary choices only on the free columns, reconstruct the pivot columns, and check each reconstructed pivot is also ternary. Do not infer injectivity merely from a nonzero nullity. The [single-ratio collision paper](https://github.com/eliottcassidy2000/math/blob/377dd4f56f6cf19ce3d89850facc8eebb5833dad/research/gilbreath-one-ratio-capacity-eight-bit-threshold.md) gives the same multiplicative-to-linear pass for a single row; here keeping both named valuation frames sharply reduces the search.

For pair order 12, 13, 14, 23, 24, 34, the nullities at full width 25 are 0,0,1,0,2,2, and at guarded width 40 they are 0,1,6,0,8,4. In each case every nonzero ternary choice is rejected. The largest check has just 3^8 free choices.

The width-26 collision is between supports {4,6,7,17,25} and {3,8,12,13,19}, on the increasing-factor, zero-based index. Both products are 100245600 at c=2 and 134184960 at c=4. It persists at every greater width in the full-guard pattern. A reusable search move is to branch on guard changes at a coordinate where the two colliding masks differ: changing other guard entries cannot separate that pair. Further guard repairs must keep each bit visible in at least three rows, or two rows would necessarily miss it in a distance-three code.

## Replay

```js
function columns(M,a,b){let cols=[];for(let j=0;j<M;j++){let col=[];for(let c of [a,b]){let n=4*j+c;for(let p=2;p<=n;p++)if(n%p===0){let k=0;while(n%p===0){n/=p;k++;}col.push([p*5+c,k]);}}cols.push(col);}return cols;}
function certify(M,G){
 const P=1009, z=x=>(x%P+P)%P, inv=[0,1];
 for(let j=2;j<P;j++)inv[j]=P-(Math.floor(P/j)*inv[P%j])%P;
 const ns=[];
 for(let a=1;a<=3;a++)for(let b=a+1;b<=4;b++){
   const rows=new Map();
   columns(M,a,b).forEach((col,j)=>{for(let [p,e] of col){
     if(G.some(([c,i])=>i===j&&p%5===c))continue;
     if(!rows.has(p))rows.set(p,Array(M).fill(0));
     rows.get(p)[j]=e;
   }});
   const R=[...rows.values()],pv=[],free=[];
   let r=0;
   for(let j=0;j<M;j++){
     let k=r;while(k<R.length&&!R[k][j])k++;
     if(k===R.length){free.push(j);continue;}
     [R[k],R[r]]=[R[r],R[k]];
     let u=inv[R[r][j]];
     R[r]=R[r].map(v=>z(v*u));
     for(let i=0;i<R.length;i++)if(i!==r&&R[i][j]){
       let w=R[i][j];R[i]=R[i].map((v,l)=>z(v-w*R[r][l]));
     }
     pv.push(j);r++;
   }
   ns.push(free.length);
   let x=[];
   function check(i){
     if(i<free.length){for(let a of [-1,0,1]){x[i]=a;check(i+1);}return;}
     if(!x.some(Boolean))return;
     if(pv.every((_,h)=>[0,1,P-1].includes(z(-free.reduce((s,k,j)=>s+R[h][k]*x[j],0)))))
       throw Error("ternary ambiguity at "+[M,a,b]);
   }
   check(0);
 }
 return ns;
}
console.log(certify(25,[]),certify(40,[[1,4],[3,1],[4,3],[4,11],[2,7]]));
for(const c of [2,4]){
 const prod=A=>A.reduce((x,j)=>x*BigInt(4*j+c),1n);
 if(prod([4,6,7,17,25])!==prod([3,8,12,13,19]))throw Error("collision");
}
```

No test here asserts that all of these abstract masks occur on prime strips.
