# The all-prime wheel lowers the two-loss endpoint optimum from 10 to 9

Write the positive half-gaps as x_i+1, with x_i∈[0,M]. At depth 11 require apex M−2, two below the largest possible positive-depth value (the initial translation does not change the difference rows). For every integer M≥1009, any block of consecutive primes **starting above 13** that satisfies this condition has smaller endpoint deviation min(q(x_0),q(x_11)) at most **9**, where q(x)=min(x,M−x). The upper bound holds even without consecutiveness if the prescribed prime endpoints all exceed 13. Across cap values there are admissible templates attaining 9. That sharpness is for congruence admissibility, not actual consecutive primes.

The [unrestricted two-loss replay](https://github.com/eliottcassidy2000/math/blob/f42f00ccd9f4840d3d3e7722ec92831f792e5543/research/weil-gilbreath-deficit-two-needs-two-losses.md) gives maxima 8,8,10 at depths 9,10,11. The all-prime filtered replay gives 6,6,9. This applies the [top-height wheel](https://github.com/eliottcassidy2000/math/blob/14bd0ddde868cd8fe62817d23cfb98e2abb2d7a9/research/cauchy-gilbreath-fixed-cap-top-height-exact-wheel.md) one height lower; the raw half-gap alphabet is no longer binary.

## Why the cap search is exact

The linked high-cap transport fixes every cap bit b_i and signed error e_i, so each positive half-gap is 1+b_iM+e_i. Starting phase and cap can both vary. Prefix sums of these half-gaps, including the zero prefix, are affine in M. At an odd prime p, actual full-gap offsets are twice those prefix sums, which does not affect the number of occupied residue classes. For a fixed M residue the endpoint tuple is admissible precisely when its prefix sums omit a class. For any prime larger than the number of sites, this is automatic. At p=2 the actual full offsets are all even.

The checker tries all M residues at each of 3,5,7,11,13. At each prime the admissible cap residues may be chosen separately: CRT then picks one M above the threshold, and CRT on the start residues gives an origin avoiding all listed divisibilities. This is exact for existence of an admissible template at some cap. The condition is necessary at each fixed cap, but the maxima in the table are not claimed attainable at every fixed cap. Unlike in the unrestricted replay, the base complement need not preserve wheel admissibility, so the last turn is *not* fixed. Reflection is safe, because it translates and negates the offsets.

A depth-11 attaining template in shifted x coordinates is
```
M−15, M−15, M−5, M−1, M, M, M, M, 0, M−1, M−2, M−9
```
The allowed M residues are {2} mod 3, {4} mod 5, {0,1,2,6} mod 7, and all residues mod 11 and 13. This is 572 cap classes mod 15015 for this particular witness. No actual prime copy is asserted.

```js
const wheel=(v,M)=>{
 for(const p of [3,5,7,11,13]){
 let any=false;
 for(let h=0;h<p&&!any;h++){
   let r=0,a=1;
   for(const x of v){r=(r+1+x+(x>M/2?h-M:0))%p;if(r<0)r+=p;a|=1<<r;}
   if(a!==((1<<p)-1))any=true;
 }
 if(!any)return false;
 }return true;
};function replay(M,N,D){
 const V=Array.from({length:N+1},(_,i)=>new Int32Array(i+1));
 V[0][0]=M-D;
 let best=-1,witness;
 const q=x=>Math.min(x,M-x);
 function grow(k,p){
  const old=V[k-1],v=V[k];
  for(let t=0;t<(k===1?1:2);t++){
   const m=p+t,s=p+1-t;
   for(let l=0;l<=M-old[p];l++){
    v[m]=old[p]+l;v[s]=l;fill(p-1,-1);
   }
   function fill(i,dir){
    if(i<0){fill(p+2,1);return;}
    if(i>k){
     if(k<N)grow(k+1,m);
     else{
      const z=Math.min(q(v[0]),q(v[k]));
      if(z>best&&wheel(v,M)){best=z;witness=Array.from(v);}
     }
     return;
    }
    const a=v[i-dir],b=old[dir<0?i:i-1];
    if(a+b<=M){v[i]=a+b;fill(i+dir,dir);}
    if(b>0&&a>=b){v[i]=a-b;fill(i+dir,dir);}
   }
  }
 }
 grow(1,0);
 return [best,witness];
}

for (const [n,want] of [[9,6],[10,6],[11,9]]) {
 const [score,w]=replay(5000,n,2);
 if(score!==want||!wheel(w,5000)) throw Error("wheel result");
 let a=w;
 while(a.length>1)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));
 if(a[0]!==4998)throw Error("wrong apex");
}
```
