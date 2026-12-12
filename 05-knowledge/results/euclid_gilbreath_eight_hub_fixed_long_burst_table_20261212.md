# Eight-hub fixed banks: the entire long-burst table

In the [row-88 winding ring](https://github.com/eliottcassidy2000/math/commit/497240a220e99c4ff3cdc318bec030e52283f3e5), take one fixed bank before a contiguous burst is revealed. For the literal 128-site board with B=8 bundles of m=4 columns, L=32, and burst L+r, 0<=r<=7, the exact budget for winding distance d>=1 is

    16 ceil(8d/(8-r))   if d<=8-r,
    impossible         otherwise.

Every minimum bank consists exclusively of full bundles. The minimizing banks are exactly the f=ceil(8d/(8-r)) full-bundle sets for which any r consecutive bundle residues contain at most f-d of the selected bundles. In particular, for correcting one wrong read (d=3), the cost at bursts 32..37 is 48,64,64,80,96,128, with respectively 56,70,2,8,4,1 minimum banks.

This extends the [first-jump and adaptive result](https://github.com/eliottcassidy2000/math/commit/57c65e99234410d7bdea57105e7e7ccbaa8c0b4f) on the same code. The row-86 arithmetic ancestry is a tighter later constraint; this calculation is specifically about the C89 ring, not prime occurrence or the smaller phase code.

## Upper bound and the partial-bank estimate

Put g=B-r and F=ceil(dB/g). A full bank of f bundles loses exactly the full bundles among the r consecutive double-hit residues. Any balanced circular placement of F bundles guarantees d survivors: the length-B mechanical word with increments floor((i+1)F/B)-floor(iF/B) puts at most ceil(rF/B) in any r consecutive residues, and F-ceil(rF/B)=floor(gF/B)>=d. If d>g the full 128-site bank fails.

Drop any incomplete read pair and any bundle with a missing column: neither helps the distance. A partial live bundle has one pair per column and z double-read columns, 0<=z<m. The m-z weak pair positions on the start circle modulo 2L have a common residue modulo B. As in the interval proof, bursts missing them form at most one interval of length at most B(z+1)-r. Of that interval at most (z+1)g starts avoid the r killed residues, using z full cycles modulo B and one remaining interval of length g. Thus this partial bundle's average contribution is at most (z+1)g/(2Bm). With m+z pairs, the ratio (z+1)/(m+z) is at most m/(2m-1), with equality only at z=m-1. A full bundle averages g/B exactly. If P is the total pair cost and f bundles are full, the average distance, divided by g/B, is at most

    f + (P-2mf)/(2(2m-1)).

## Necessity and all equality cases

Consider any bank of at most 2mF pairs. At r=0 the mean ratio per pair is strictly better for full bundles than for partial ones (m=4), so exactly F=d full bundles are necessary. For r>=1, suppose f=F-k.

If k>=2 then the normalized average is at most F-k(m-1)/(2m-1) <= F-6/7. But the required normalized distance dB/g is at least F-(1-1/g) >= F-6/7. Equality could only occur for g=7,d=1,k=2. Then f=0 and the full pair budget is 16, whereas achieving equality in every partial ratio would require each partial bundle to cost 7 pairs. Sixteen is not a multiple of seven. So k>=2 is impossible.

If k=1, the F-1 full bundles are insufficient at some burst residue modulo B, since their average is below d. The same deficit occurs simultaneously at starts t and t+L. One partial bundle can help at most one of the two starts: a chosen pair in any weak column cannot survive both. Therefore there must be at least two partial bundles. Only 2m pairs remain, so both are all-weak and there are no others. Each of these two must help at one of t,t+L for *every phase* of the deficient residue. Its support projected modulo L is one interval of length g<=B-1 by the minimum-bank interval lemma. It cannot contain two of the phases spaced exactly B apart (there are four such phases). This rules out k=1.

Consequently f>=F, yielding the claimed budget, and at equality there is no other read besides the F full bundles. Counting those over the eight-mask circular bank gives the complete equality census.

## Literal replay

Prints (cost, count) at every feasible d for each burst length 32+r. The proof excludes partial banks; the replay verifies all full masks at all 128 starts.

```js
const pc=x=>{let c=0;for(;x;x&=x-1)c++;return c;};
const B=8,m=4,L=B*m,N=4*L;
function dist(mask,start,b){
 const has=i=>(mask>>(i%B)&1)&& (i-start+N)%N>=b;
 let score=0;
 for(let a=0;a<B;a++){
   let v=2;
   for(let j=a;j<L;j+=B) v=Math.min(v,+(has(j)&&has(j+2*L))+(has(j+L)&&has(j+3*L)));
   score+=v;
 }
 return score;
}
const out=[];
for(let r=0;r<B;r++){
 const line=[];
 for(let d=1;d<=B-r;d++){
   const f=Math.ceil(d*B/(B-r));
   const full=Array.from({length:2**B},(_,x)=>x).filter(x=>pc(x)===f);
   const good=full.filter(x=>Array.from({length:N},(_,t)=>t).every(t=>dist(x,t,L+r)>=d));
   const balanced=Array.from({length:B},(_,i)=>((Math.floor((i+1)*f/B)-Math.floor(i*f/B))<<i)).reduce((a,b)=>a+b);
   if(!good.includes(balanced))throw Error([r,d]);
   line.push([16*f,good.length]);
 }
 out.push(line);
}
console.log(out);
```
