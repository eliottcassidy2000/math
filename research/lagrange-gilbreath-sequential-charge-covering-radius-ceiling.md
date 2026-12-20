# A half-block covering-radius bound tightens the sequential Gilbreath ceiling

This concerns the **sequential** charge schedule used in [the cap–width curve](https://github.com/eliottcassidy2000/math/blob/8972661fd5b29df092c8f51c50b88f4727204ff7/research/shannon-gilbreath-exact-pascal-cap-width-curve-and-ceiling.md): wait for one site to become certified binary, then require B−1 predecessor ones to certify the next, using a common deadline. It is not an upper bound for the real nonlinear triangle. In particular the [paired cooling theorem](https://github.com/eliottcassidy2000/math/blob/1038afb752c28b256461ad433721bc2dd3831a05/research/erdos-gilbreath-paired-cooling-502-terminal-gaps.md) changes the schedule and can exceed its ceiling.

For j free earlier parity bits and a window of length t, let ρ(j,t) be the covering radius of the code given by the first j columns of Pascal mod 2, evaluated on those t consecutive positions. This is the largest, over baseline words, of the minimum number of ones after an allowed parity correction. By the binomial translation identity the code, hence its covering radius, is independent of the window start. Use ρ(0,t)=t. For j≥1, the prior guarantees are ρ(j,t)≤min(floor(t/2),max(0,t−j)).

## New recursion for a partial dyadic window

Let R be the least power of 2 at least j. If j<t≤R and j>R/2, then the exact relation is
```
ρ(j,t) = ρ(j−R/2, t−R/2).
```
The first half of the coordinates is wholly present. Its flips are a free word because the full smaller Pascal matrix is invertible. On the t−R/2 present row pairs, the difference of their flips is the degree-truncated smaller Pascal word of dimension j−R/2. Once that difference is fixed, independently choose the free flip on each upper/lower pair: the least cost there is zero if its baseline XOR agrees with the difference word and one otherwise. Unpaired upper rows can all be matched. Any lower-dimensional baseline XOR can be realized, so taking maxima proves equality. When the smaller window exceeds its own least dyadic period, we stop the recursion and use the old inequalities. This gives a valid upper bound on the guaranteed-ones count for every baseline.

At j=1,025 and B=512, the complementary word is a repetition code, so the first possible window is exactly **2,046** rather than the earlier lower bound **1,536**. This is a local optimal covering-radius statement, not an assertion that the actual prime tape supplies that best baseline.

## Effect on the universal width bound

At the original common deadline 4,692,519, summing the resulting necessary stage lengths gives:

| B | Old ceiling | New ceiling |
|---:|---:|---:|
| 8192 | 286 | 286 |
| 4096 | 573 | 573 |
| 2048 | 1146 | 1146 |
| 1024 | 2040 | 2040 |
| 512 | 2552 | 2468 |
| 256 | 2808 | 2756 |
| 128 | 2936 | 2908 |
| 110 | 2954 | 2933 |

For example B=128 drops from 2,936 to **2,908**. It still does not rule out improving the existing certificate of 2,758 within that range. The ceiling refers only to this uniform per-stage, full-charge method.

```js
const got=(()=>{
const N=4692519;
const ceilPow2=j=>j<=1?1:2**Math.ceil(Math.log2(j));
function r(j,t){
 if(t<=j)return 0;
 if(j===0)return t;
 const R=ceilPow2(j), b=Math.min(Math.floor(t/2),t-j);
 return R>1&&t<=R?Math.min(b,r(j-(R>>1),t-(R>>1))):b;
}
function lower(j,d){
 if(j===0)return d;
 let a=Math.max(j+d,2*d),R=ceilPow2(j),b=Math.max(a,R+1);
 while(a<b){let m=Math.floor((a+b)/2);if(r(j,m)>=d)b=m;else a=m+1;}return a;
}
const out=[];
for(const B of [8192,4096,2048,1024,512,256,128,110]){
 const d=B-1;let t=16,u=16,j=0,k=0,imax=null;
 while(t+lower(j,d)<=N){const v=lower(j,d),z=j===0?d:Math.max(j+d,2*d);if(j>0&&r(j,Math.max(z,1))<d&&(imax===null||v-z>imax[1]))imax=[j,v-z,z,v];t+=v;j++;}
 while(u+(k===0?d:Math.max(k+d,2*d))<=N){u+=k===0?d:Math.max(k+d,2*d);k++;}
 out.push([B,k,j,t,lower(j,d),imax]);
}
return out;
})();
if(JSON.stringify(got)!=="[[8192,286,286,4677077,16382,null],[4096,573,573,4688791,8190,null],[2048,1146,1146,4689693,4094,null],[1024,2040,2040,4689470,3063,[1025,1,2048,2049]],[512,2552,2468,4692173,3070,[1025,510,1536,2046]],[256,2808,2756,4691731,3070,[513,254,768,1022]],[128,2936,2908,4691503,3070,[257,126,384,510]],[110,2954,2933,4692213,3042,[257,108,366,474]]]")throw Error(JSON.stringify(got));
```
