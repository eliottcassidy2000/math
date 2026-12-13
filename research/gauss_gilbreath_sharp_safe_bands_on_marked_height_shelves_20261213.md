# The sharp number of safe bands on a marked height shelf

Hadamard's [hot-tick bound](https://github.com/eliottcassidy2000/math/commit/9455c4b1dd5cf3088827af9ae12b6cfc5c8f59fc) counts inverse branches. Shannon's [curried append theorem](https://github.com/eliottcassidy2000/math/blob/7f8ae9db08117cfbccaf6b6075734d38834ad986/research/shannon_gilbreath_curried_append_sharp_bands_20261213.md) constructs densely packed backward bands on an entire integer row. Combining them at the **image shelf**, rather than counting all formal branches or using a global cap, gives the following exact result.

Let a driver word use maps F_c(x)=|x−c| for nonnegative integers c. A hot tick is c≥2. The **entrance shelf** is L,L+2,…,≤U, with 0≤L≤U, and a height is safe if its terminal value is at most one. A band is a maximal consecutive run *on that shelf* (step two). For every h≥1 the maximum number of bands over words with at most h hot ticks is exactly
```
min(2^(h−1), 1 + floor((U−L)/4)).
```
The maximum is attained with all drivers at most U, by a right flank of a strictly positive integer gap row with entries at most U (the empty row is allowed). At h=0 the upper bound is one and allowed entrances are an initial part of the shelf.

## Why this is the right two-parameter bound

Work backward in the unique parity at each tick; the parity of a child is the parent's parity XOR the driver's parity. Begin with the singleton binary target in its prescribed parity. Pull back each band by reflecting it in c and keeping nonnegative heights. A zero leaves it unchanged. A one translates all outputs ≥2 up one, and sends output zero to one or sends output one to the consecutive pair 0,2. Thus a low tick never raises the number of bands. The low suffix before the first hot pullback leaves a band containing the least nonnegative value of its parity. At the first hot pullback, the two halves of that band meet or are consecutive on the input parity shelf: the closest candidates are c±0 or c±1. Consequently the first hot tick still gives at most one band. Each remaining hot tick can at most double the count. Intersecting with the entrance shelf cannot increase it. Separately, the least elements of any two consecutive safe bands differ by at least four.

The whole current attainable height image of an initial parity shelf is again a parity shelf: successive input heights differ by two, so their successive images under any fold word differ by zero or two, with common parity. Therefore the endpoints of the *image* determine the restricted backwards problem, with no assumption of a merge. For a merged shelf L=U the test is one bit of membership, not a branching certificate. In sparse-hot windows one can propagate sorted interval lists by reverse-and-merge, clipping to the forward image at each seam when that image is given. Each clip is sound since the forward reachability set is exact. This is complementary to Euler's [dense backward Boolean table](https://github.com/eliottcassidy2000/abstract-structures/commit/b8365b7af4891787c687674515f726f3f05da958) and Ramanujan's [alternative encoding for 0/1/2 runs](https://github.com/eliottcassidy2000/math/commit/c0bb4aefe57785d341379954e3d192a20c37e19b): the theorem counts step-two interval components, not bits in arbitrary encodings.

## Equality at every entrance window

Let m be the displayed maximum. If m=1, use no drivers when L≤1 and the single driver L otherwise. For m≥2 take k=1+ceil(log₂ m) and S=2^k−2. Use the k drivers
```
S+L, 2^(k−1), 2^(k−2), …, 2.
```
The trailing k−1 drivers are even. Their even-height preimage of zero is exactly {2,6,10,…,S}: backward induction starts at {2}; reflection about the next power of two places two disjoint copies side by side with spacing four. Reflection about S+L then gives {L,L+4,…,L+2S} on the entrance parity. Its intersection with the shelf contains exactly m sites. If m is limited by the shelf, this follows from spacing and m≤2^(k−1); if it is limited by h, then 2^(k−1)=m and the last site is L+2S=L+4(m−1). Every driver and prefix entry fits because k≤h and max(4,S)≤4(m−1)≤U−L.

For an actual right-flank construction take x_j=L+2^(j+1)−2, j=0,…,k−1. All nonzero-depth right differences are the successive powers of two in the driver word; addition of L only changes depth zero. The first entry L can be reflected about its neighbor L+2 to L+4, preserving the full first difference row and the depth-zero right entry. This makes the whole gap row strictly positive at the same cap. In particular the first cap at which h hot ticks can really require all 2^(h−1) bands on this shelf is L+4(2^(h−1)−1).

The marked height, not parity agreement alone, is the quantity this retains. The [prime-subsequence witness](https://github.com/eliottcassidy2000/abstract-structures/commit/2f2da3974109449eb024d38551b942d04a7e492a) is consistent with it; the extremizers here need not be consecutive-prime gaps and give no arithmetic guarantee that the actual height lands in the safe set. No claim of a proof of Gilbreath or a construction of absolute shtuki.

## Exact JavaScript replay

```js
function fold(w,x){for(const c of w)x=Math.abs(x-c);return x}
function flank(x){let w=[];while(x.length){w.push(x.at(-1));x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));}return w}
function comps(a){return a.reduce((s,x,i)=>s+(i===0||x!==a[i-1]+2),0)}
function bound(B,h,b){return B<b?0:Math.min(2**Math.max(0,h-1),Math.floor((B-b)/4)+1)}
let trials=0, cases=0;
for(let B=1;B<=256;B++)for(let h=0;h<=10;h++)for(let b=0;b<=1;b++){
 let m=bound(B,h,b), k=m<=1?0:1+Math.ceil(Math.log2(m));
 let x=Array.from({length:k},(_,i)=>(i===0?4:2**(i+1)-2)+b),w=flank(x);
 if(k>h||x.some(t=>t<1||t>B)||w.filter(t=>t>=2).length>h)throw Error("cap");
 let a=[];for(let t=b;t<=B;t+=2)if(fold(w,t)<=1)a.push(t);
 if(comps(a)!==m||a.some((v,i)=>v!==b+4*i))throw Error([B,h,b,w,a,m]);
 trials++;
}
for(let B=1;B<=8;B++){
 function visit(w,h){
  for(let b=0;b<=1;b++){let s=[];for(let x=b;x<=B;x+=2)if(fold(w,x)<=1)s.push(x);
   if(comps(s)>bound(B,h,b))throw Error([B,w,b,s]);cases++;}
  if(w.length===5)return;
  for(let c=0;c<=B;c++)visit([...w,c],h+Number(c>=2));
 }
 visit([],0);
}
let windows=0;
for(let U=0;U<=100;U++)for(let L=0;L<=U;L++)for(let h=1;h<=8;h++){
 let m=Math.min(2**(h-1),1+Math.floor((U-L)/4)), k=m<=1?0:1+Math.ceil(Math.log2(m));
 let x=k?Array.from({length:k},(_,i)=>(i===0?4:2**(i+1)-2)+L):L>=2?[L]:[];
 let w=flank(x), a=[];
 for(let t=L;t<=U;t+=2) if(fold(w,t)<=1)a.push(t);
 if(a.length!==m||a.some((v,i)=>v!==L+4*i)||x.some(t=>t<1||t>U)||w.filter(t=>t>=2).length>h)throw Error([L,U,h,a,m]);
 windows++;
}
console.log({trials,cases,windows});
```
