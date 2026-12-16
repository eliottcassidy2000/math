# The full menu of one-mark wheel returns in a wide period

[Littlewood's third-amplitude boundary](https://github.com/eliottcassidy2000/math/blob/70a8e0398dcb27308b859eb7035758f92114a27b/research/littlewood-gilbreath-one-mark-prime-wheel-third-amplitude-boundary.md) determines when a third letter fits. For a wide period there is a closed formula for **every** legal letter. Near the edge, moving the mark away from the center can permit *more* letters: the broken endpoint interval can preserve a missing residue. The result is for separate starts on one prime wheel, not for the actual prime tape.

Let p be odd prime, let the period R satisfy (p−1)/2≤R<p, and repeat k≥4 times. The proof does not require R,k dyadic. Normalize nonzero filler to 1. Put j fillers before the mark and l=R−1−j after it, and u=min(j,l). A marked gap corresponds bijectively to a net period return δ modulo p. Set
```
H = p−1−R,
A(u) = min(floor(H/(k−2)), floor((H+u)/(k−1))),
B = floor(H/k),   C = floor(H/(k−1)).
```
The full legal return set (using signed representatives) is
```
{0,…,A(u)} ∪ {−d : 1≤d≤B} ∪ {−d : u+2≤d≤C}.
```
The last set is an endpoint bonus and may overlap the preceding one. The number of distinct legal letters is therefore
```
1 + A(u) + B + max(0, C−max(B,u+1)).
```
To maximize over mark positions it suffices to compare **u=max(0,B−1)** and **u=floor((R−1)/2)**. At p=31,R=16,k=8 an end mark gives −2,−1,0,1,2; a central mark loses −2 and gives four letters. This is a genuine fifth letter, not a change of starts within one marked amplitude. On the earlier saturation R+k=p+1 this specializes to only 0 and +1 at an interior mark, and only 0 at the end.

## Proof

The internal seam intervals have starts (or centers) nδ, n=1,…,k−1, all with the same translated length-R footprint [−l,j]. If zero can be avoided after rotating the start, the k−1 centers lie in a cyclic interval of length p−R (the complement of the forbidden centers). Unwrap that interval. Every actual center-to-center increment lies between −(p−1)/2 and (p−1)/2 and represents δ, so all increments are the same signed δ. Thus for δ≠0, (k−2)|δ|≤H, hence 2|δ|≤R. The internal intervals now join on the integer line. Return zero has the original length-R footprint.

For δ=d>0, the internal footprint has length R+(k−2)d. The initial [0,j] and terminal kd+[−l,0] extend it by (d−l)_+ and (d−j)_+ respectively. No holes form since d≤R. At most one extension is nonzero because 2d≤R. Its length is therefore below p iff d≤A(u).

For δ=−d, the internal footprint leaves a cyclic interval of length h=p−R−(k−2)d. Number its missing places 0,…,h−1 from the upper endpoint of the internal interval. In these coordinates the initial and terminal pieces cover, after intersecting with [0,h−1], exactly
```
[d−j−1, d−1]     and     [h−d, h−d+l].
```
This follows by direct translation of [0,j] and −kd+[−l,0]. The portions outside the missing arc remain outside it after wrapping (each endpoint run has length at most R). At least one of j,l is ≥d−1 since 2d≤R. If h≤d that longer run covers the entire missing arc. If h>2d there is always a gap. For d<h≤2d the arc is covered iff both j,l≥d−1: if one is shorter it misses the corresponding outer endpoint, and the other run cannot reach that endpoint. Thus negative d is legal exactly when h>2d or h>d and u≤d−2, yielding the two negative intervals in the formula.

For the optimal mark, A(u) is nondecreasing, with increments at most one. The extra negative count stays constant up to u=B−1 while possible, then decreases by one per step until zero, then stays zero. Hence the first segment is nondecreasing in total, the middle nonincreasing, and the last nondecreasing. If C=B the bonus is zero outright. This gives the stated two candidate offsets.

**Common-start check at a central mark.** There the bonus is empty, and all legal footprints are integer intervals containing the initial endpoint, from returns −B through A. Their union has length R+kB+(k−1)A+(A−j)_+ before reduction. Thus precisely max(0,p minus that length) starts work for *every* one of the legal returns at this mark. This is separate from gluing the blocks in a sequence.

## Replay

```js
function verify(){

const mod=(x,p)=>(x%p+p)%p;
function size(p,R,j,returns){
 const x0=0;let x=x0,S=new Set([x0]);
 for(const d of returns)for(let i=0;i<R;i++){x=mod(x+(i===j?d-R+1:1),p);S.add(x);}
 return S;
}
let checks=0,common=0;
for(let p=5;p<=131;p+=2){
 if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(i=>p%i===0))continue;
 for(let R=2;R<p;R*=2)if(2*R>=p-1)
  for(let k=4;k<=Math.min(p+2,24);k*=2)for(let j=0;j<R;j++){
   let A=0,B=Math.floor((p-1-R)/k),C=Math.floor((p-1-R)/(k-1)),u=Math.min(j,R-1-j),T=new Set();
   for(let d=1;d<=Math.floor((p-1)/2);d++){
    if(R+(k-2)*d+Math.max(0,d-j)+Math.max(0,d-(R-1-j))<=p-1)A=d;
   }
   for(let d=-(p-1)/2;d<=(p-1)/2;d++){
    const z=size(p,R,j,Array(k).fill(d)),legal=(d>=0&&d<=A)||(d<0&&(-d<=B||(-d>=u+2&&-d<=C)));
    if((z.size<p)!==legal)throw Error([p,R,k,j,d,A,B,z.size]);
    if(legal){for(const w of z)T.add(w);}
    checks++;
   }
   const predict=Math.min(p,R+k*B+(k-1)*A+Math.max(0,A-j));
   if(j===Math.floor((R-1)/2)){if(T.size!==predict)throw Error("common start");common++;}
  }
}
return [checks,common];
}
const v=verify();
if(String(v)!=="323678,89")throw Error("census");
```
