# Split-prime coverage: only one off-axis repair

Let p≡1 mod 3 and fix a primitive cube root ω. Use the image of
```
(x,y,z) ↦ (s,t,c)=(x+y+z, x²+y²+z², x³+ω² y³+ω z³).
```
The Fourier cubic from [Littlewood's split-prime entry](https://github.com/eliottcassidy2000/math/commit/a453dc1c4c99218ab63933839905a08353c9a407) gives a full modular translate cover using at most 3 log(p)/log(3)+O(1) **vertical** translates and exactly one more translate not on the vertical axis. The latter only needs to repair the lower origin. A bounded lower box is not needed. The leading term is an upper bound, not a matching lower bound.

## Exact classification of exceptional slices

Write u=x+ω²y+ωz and v=x+ωy+ω²z. Invert the Fourier matrix and expand:
```
r=uv=(3t−s²)/2,       3c=(s²+r)u+s v².
```
At r≠0, the parameter v ranges over F_p^× and 3c=s v²+r(s²+r)/v.

* If s r(s²+r)≠0 this is the ordinary three-sheet cover. The three finite critical points satisfy v³=r(s²+r)/(2s); their values 3sv² are distinct. The finite branch inertias are transpositions and the tame group is S3. Thus the missing fraction is 1/3+O(p^−1/2) uniformly by finite-field Chebotarev, with absolute constant (bounded degree and branch count).
* If r≠0 and s=0 the image is all of F_p except 0.
* If r≠0 and s²+r=0 the image is (s/3)·(F_p^×)². Regardless of the number of slices, there are only **two distinct vertical images** here, depending on the square class of s/3.
* If r=0 and s≠0, take v=0 and vary u: the slice is onto.
* At r=s=0 the image is {0}, so that entire vertical line cannot be covered by fewer than p vertical translations alone.

## Covering theorem

Take m independent uniform vertical shifts, with m=ceil(3 log(p)/log(3))+C for a fixed sufficiently large C. On the ordinary slices there are at most p³ target triples, so the expected number of uncovered triples there is at most p³(1/3+O(p^−1/2))^m. On the square slices, test just the two distinct vertical images against all p target heights: the expected number of failed tests is at most 2p((p+1)/(2p))^m=o(1). On the inverse slices the same bound is p·p^−m. Their sum is less than 1 for sufficiently large p and fixed C, giving a successful menu. It can be constructed by conditional expectation, computing these exact finite miss fractions and selecting the next shift minimizing the remaining expectation. Repeated shifts can be dropped.

Finally add the single translate with shift (−1,−1/3,0) in (s,t,c) coordinates. The entire slice with s=1 and t=1/3 has r=0 and therefore moves onto the origin line. Together these translates cover the entire cube. This uses a common menu, not a separate shift chosen for each target. The algebraic improvement is to count exceptional *images*, not exceptional slices. No integer-basis statement follows from the modular cover.

## Exact replay of Fourier and exceptional images

```js
for(const p of [7,13,19,31,37,43,61,67,73,97]){
 const m=x=>(x%p+p)%p;
 const w=Array.from({length:p-2},(_,i)=>i+2).find(x=>m(x*x+x+1)===0);
 const w2=m(w*w),i3=Array.from({length:p},(_,i)=>i).find(i=>m(3*i)===1);
 const read=new Map;
 for(let x=0;x<p;x++)for(let y=0;y<p;y++)for(let z=0;z<p;z++){
  const s=m(x+y+z),u=m(x+w2*y+w*z),v=m(x+w*y+w2*z),r=m(u*v),c=m(x*x*x+w2*y*y*y+w*z*z*z);
  if(m(3*c)!==m((s*s+r)*u+s*v*v))throw Error("Fourier");
  const key=s*p+r;if(!read.has(key))read.set(key,new Set);read.get(key).add(c);
 }
 for(let s=0;s<p;s++)for(let r=0;r<p;r++){
  const I=read.get(s*p+r);
  if(r===0&&I.size!==(s===0?1:p))throw Error("zero-product");
  if(r!==0&&s===0&&I.size!==p-1)throw Error("inverse");
  if(r!==0&&m(s*s+r)===0){
   const S=new Set(Array.from({length:p-1},(_,i)=>m(i3*s*(i+1)*(i+1))));
   if(I.size!==S.size||[...I].some(x=>!S.has(x)))throw Error("square");
  }
 }
}
console.log("ten split fields pass");
```
