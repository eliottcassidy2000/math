# The first 4,096 Gilbreath wall cells survive 2^2949 raw-gap tapes

**Exact finite robust certificate.** Start with the 4,096 consecutive half-gaps between the odd primes 3 and 38,903 (endpoints included). Keep half-gaps 1 and 2 exactly. For all larger half-gaps retain only the four-wide band [3,6], [7,10], [11,14], ... and the parity bit. There are two choices per marked large gap, independently, so these observations describe exactly 2^2949 different raw tapes. Every one of the tapes has column-zero entries in {0,1} at depths 0 through 4,095 after iterating adjacent absolute differences on the half-gaps. In particular this certifies the leading ones for the actual prime input. It makes no claim about later depths.

## Preserve the shared middle

A box is an arithmetic progression of step two, so it preserves Rule 90 parity. For two boxes the largest possible absolute difference is max(R_1−L_2,R_2−L_1), and the least is max(parity of the difference, L_1−R_2,L_2−R_1). For three boxes keep the shared middle in the two-step expression

    ||a−b|−|b−c||.

For fixed a,c it is constant outside their interval and V-shaped inside, hence its maximum on the middle box is attained at one of the two extrema. For fixed such b, the maximum over the outside boxes is the larger of (farthest left distance minus nearest right distance) and (farthest right distance minus nearest left distance). This independently gives [Gauss's shared-parent cap](https://github.com/eliottcassidy2000/math/blob/dc6d97c5630a92123976802af48298b660e5770b/research/gauss-gilbreath-shared-parent-exact-two-row-staircase-bound.md). At each depth use the one-step box to propagate both endpoints and intersect the upper endpoint with this two-step bound from the preceding-but-one row. Each bound is valid on every completion even though neighboring boxes need not be independently realizable. Only the top-row color data are used; the full triangle in the replay is a diagnostic assertion, never an input to the update.

As controls on the same colors, the one-row envelope certifies only 8 of the 4,096 leading cells. The two-row envelope certifies all of them and removes over 6.29 million false orange possibilities relative to the one-row envelope. It still leaves 2,074,414 false orange possibilities **inside** the triangle, so the wall certificate does not promise a sparse global cover. This is a stronger finite statement than checking the same leading bits on the actual tape alone: all independent choices inside the raw boxes are covered.

For original Gilbreath indexing, the first difference row begins with 1 (from 2 and 3), followed by twice the normalized half-gap tape. Inductively, a normalized tail value 0 or 1 next to that odd edge keeps the next leading value at 1. This identifies precisely the finite implication and does not presume arbitrary synthetic completions are consecutive-prime tapes.

**Archive parallels.** [Euclid's path tolls](https://github.com/eliottcassidy2000/math/blob/61e85a519604ab80c3f09232b8f71b0e83f1d24a/research/euclid-gilbreath-leading-wall-path-tolls-and-critical-orange-cell.md) read interior thresholds to charge paths; the present certificate reads no interior values. [Packed BSD comparisons](https://github.com/eliottcassidy2000/math/blob/cd743f7a19504c5f372b545f4a489e7a95aaf25e/research/weil-bsd-packed-anchor-prefix-mincut-arbitrary-fields.md) likewise retain the shared variable instead of choosing two unrelated extremizers. [The cap-two parity wall](https://github.com/eliottcassidy2000/math/blob/0634795cbd966fabb840fada0a30643400726dd8/research/riemann-gilbreath-orange-wall-charged-paths.md) explains why losing coordinate parity would be fatal even under a small cap. The open step is showing the two-row envelope stays below the orange threshold on the wall throughout the actual infinite tape, or finding when additional named information is needed.

```js
function run(N,K,two){
 const P=[],F=new Uint8Array(200000);for(let p=2;P.length<N+2;p++)if(!F[p]){P.push(p);for(let j=p*p;j<F.length;j+=p)F[j]=1}
 let x=P.slice(2).map((p,i)=>(p-P[i+1])/2),l=x.map(a=>a<K?a:K+4*Math.floor((a-K)/4)+((a-K)&1)),h=l.map((a,i)=>x[i]<K?a:a+2),old=null,up=null,st=[],cert=0,hot=0,miss=0,gain=0;
 const near=(L,H,q)=>q<L?L-q:q>H?q-H:((q-L)&1);
 for(let t=0;t<N;t++){
  if(h[0]<=1)cert++;else if(st.length<8)st.push(t);
  for(let i=0;i<h.length;i++){
   if(x[i]>h[i]||x[i]<l[i])throw Error([t,i,x[i],l[i],h[i]]);
   hot+=+(x[i]>=2);miss+=+(h[i]>=2&&x[i]<2);
  }
  let A=[],B=[],Y=[];
  for(let i=0;i<h.length-1;i++){
   A.push(Math.max((l[i]^l[i+1])&1,l[i]-h[i+1],l[i+1]-h[i]));
   let b=Math.max(h[i]-l[i+1],h[i+1]-l[i]);
   if(two&&old){let z=-1;for(let q of [old[i+1],up[i+1]]){
    z=Math.max(z,Math.max(Math.abs(q-old[i]),Math.abs(q-up[i]))-near(old[i+2],up[i+2],q),Math.max(Math.abs(q-old[i+2]),Math.abs(q-up[i+2]))-near(old[i],up[i],q));}
    if(z<b){b=z;gain++}
   }
   B.push(b);Y.push(Math.abs(x[i]-x[i+1]));
  }
  [old,up,l,h,x]=[l,h,A,B,Y];
 }
 return {K,two,cert,st,hot,miss,gain};
}

const a=run(4096,3,0), b=run(4096,3,1);
if(a.cert!==8 || b.cert!==4096 || b.gain!==18066 || b.miss!==2074414)throw Error(JSON.stringify([a,b]));
```
