# The third two-spike pulse and a compiler for every finite overlap window

On a zero background take positive heights A≤B at distance b=qk, with q the largest power of two dividing b. Extend [the first and second mixed pulses](https://github.com/eliottcassidy2000/math/blob/03cbf09c07ba95cbfc5de2cfe7569abcdc81b114/research/euclid-gilbreath-two-spike-second-mixed-pulse.md). Put

    C=B−A, X=|B−2A|, Y=|X−A|, U=|Y−A|,
    V=|Y−C|, W=|X−Y|.

At the third opportunity, depth **b+3q**, the new-height multiset is obtained by discarding the previously seen alphabet {0,A,B,C,X,Y} from

    {U,V}    if k≡1 mod 4;
    {W,U}    if k≡3 mod 4.

For the following q−1 rows, each multiplicity is multiplied by the usual Pascal weight 2^popcount(s) at offset s. Two surprises: when B=6A and k≡1 mod4, a new height 2A appears twice in the same row. When B=7A/5 and k≡3 mod4, this row introduces A/5 even though the second pulse was old and the third pulse introduces nothing in the k≡1 mod4 case.

## Local recurrence

After dyadic compression the row at first touch is coarse row k. Its overlap is C at index 0; the entries at −j and j, j≥1, are A and B times binom(k,j) mod 2 respectively, with zero when j>k. The first coarse fold at the overlap gives [X,A]. The second gives [Y,Y,C] for k≡1 mod4 and [X,Y,A] for k≡3 mod4. At its two outer neighbors the singleton values are A,B times binom(k+2,3) mod2, which is 1 in the first case and 0 in the second. The next fold hence gives [U,0,V,A] or [X,W,U,A]. No other coarse cells have both spikes as ancestors. During each intermediate q-block fold, coarse seam contributions propagate as separate dyadic Pascal pulses; for s<q they cannot overlap. This proves the multiplicities without requiring all earlier candidate heights to have been genuinely new.

More generally, to compile the first r coarse overlap rows it suffices to keep the **2r+1** values at addresses −r,…,r at first touch. All later overlap cones up to r lie inside that interval. By Lucas, all initial coefficients used here depend only on k modulo the least power of two strictly greater than r. Thus arbitrary large odd separations collapse to a finite residue bank for any fixed number of mixed rows. This is an exact local compiler rather than a claim of a fixed alphabet at unbounded depth.

The replay checks 32,148 third-pulse rows with positive integer A,B and separations 1–45.

```js
function check(){
let checks=0;
const D=a=>a.slice(1).map((v,j)=>Math.abs(v-a[j]));
for(let b=1;b<=45;b++)for(let A=1;A<=8;A++)for(let B=A;B<=32;B++){
 const q=b&-b,k=b/q,T=b+4*q-1,off=T;
 let a=new Int16Array(2*T+b+2);a[off]=A;a[off+b]=B;
 const X=Math.abs(B-2*A),Y=Math.abs(X-A),C=B-A,U=Math.abs(Y-A),
      Z=Math.abs(Y-C),W=Math.abs(X-Y);
 const old=new Set([0,A,B,C,X,Y]);
 const pred=k%4===1?[U,Z]:[W,U];
 let map=new Map();for(const p of pred)if(!old.has(p))map.set(p,(map.get(p)??0)+1);
 for(let t=1;t<=T;t++){
  a=D(a);
  if(t<b+3*q)continue;
  const pop=(k)=>{let s=0;for(;k;k&=k-1)s++;return s;};
  let seen=new Map();
  for(const v of a)if(!old.has(v))seen.set(v,(seen.get(v)??0)+1);
  if(seen.size!==map.size||[...map].some(([v,m])=>seen.get(v)!==m*(1<<pop(t-b-3*q))))throw Error([b,A,B,t]);
  checks++;
 }
}
return checks;}
if(check()!==32148)throw Error("pulse replay");
```
