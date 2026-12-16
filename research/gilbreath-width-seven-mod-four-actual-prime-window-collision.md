# Twenty-eight named mod-four overlap-defect reads can collide on actual consecutive primes

The [staggered pooling note](gilbreath-staggered-overlap-pools-wall-bit-gcd-and-cuts.md) gives a template gcd criterion and a periodic binary counterexample. Here the ambiguity occurs already on **actual consecutive primes**, with all reports oriented and the starts kept named relative to the window. The two windows are interior, not anchored at 2.

Begin at prime **1,348,987** or **1,404,737** and take the next 14 primes (giving 14 half-gaps). The two half-gap words are
```
8,7,18,3,2,7,5,16,5,7,2,1,14,6
3,3, 7,14,3,7,11,13,5,6,1,8, 6,4
```
On each successive absolute-difference row query **every** fitting interval of seven edges and eight sites with the oriented defect
```
    Q(d,i,7) = 2 sum of the eight entries − sum of the seven absolute gaps.
```
Read its residue mod 4. There are 28 queries (7+6+...+1) across the seven rows where the width fits. Order them by depth and then left endpoint. Both windows report the same string
```
    2231111212000312002302330011.
```
But their first-row left edges are 1 and 0 respectively. Their final apices on this 14-gap cone are also 0 and 1 respectively. So neither orientation nor the second bit of the pooled report makes this *one fixed width* a general decoder on actual prime windows.

This does not obstruct the [oriented two-width method](https://github.com/eliottcassidy2000/math/blob/11d11d4faff67ab893faa240136588091eea6a35/research/ramanujan_gilbreath_two_width_overlaps_and_oriented_wall.md), the [named guards](https://github.com/eliottcassidy2000/abstract-structures/blob/5c5d515ac737a2dc03c6cac3eabfd3f8701ded1c/abstract-concepts/gilbreath-pooled-loss-two-guards.md), or comparisons with the full starting tape supplied. It is not an anchored counterexample.

## Exact prime and residue replay
~~~js
const L=1406000,c=new Uint8Array(L+1);
for(let p=2;p*p<=L;p++)if(!c[p])for(let j=p*p;j<=L;j+=p)c[j]=1;
function replay(start){
 if(c[start])throw Error("start not prime");
 const p=[start];
 for(let i=start+1;p.length<15&&i<=L;i++)if(!c[i])p.push(i);
 if(p.length!==15)throw Error("sieve limit");
 const half=p.slice(1).map((v,i)=>(v-p[i])/2);
 let a=half, w=[], sig="";
 while(a.length){
  w.push(a[0]);
  for(let i=0;i+7<a.length;i++){
   let q=0;for(let j=0;j<=7;j++)q+=2*a[i+j];
   for(let j=0;j<7;j++)q-=Math.abs(a[i+j+1]-a[i+j]);
   sig+=q&3;
  }
  a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));
 }
 return {p,half,w,sig};
}
const a=replay(1348987),b=replay(1404737);
if(a.sig!==b.sig||a.sig!=="2231111212000312002302330011"||
  a.w[1]!==1||b.w[1]!==0||a.w[13]!==0||b.w[13]!==1)throw Error("not a witness");
console.log(a,b);
~~~
