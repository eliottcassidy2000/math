# Prime gaps at most twelve: unconditional height cutoffs 28 and 51

Extend the [unrestricted gap-ten calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/3cc6d6a5f2dc1d9183907a31a9f46efecc93f64d/abstract-concepts/gilbreath-gap-ten-unrestricted-binary-reset-depth46.md) to consecutive odd-prime windows with ordinary gaps at most twelve. The **28th half-gap difference row has height at most 3**, and the **51st row has height at most 2**. Both bounds persist at deeper rows. There is no multiplicity or spacing restriction on gaps ten or twelve. This does not show a binary reset at cap twelve.

## Why a height threshold can be propagated with a small bank

For nonnegative children x,y, |x-y| is no larger than max(x,y). Therefore a cone attaining at least h has a child attaining at least h. Its marked prime offsets are admissible at each wheel prime below the starting prime; admissibility is inherited by either child. Start with length-one half-gaps h,...,6. For each length, prepend or append each of 1,...,6 to the retained words, deduplicate, reject the wheel obstructions, and fold. This enumerates every word that can attain the threshold, without enumerating all top words of the same length.

With h=4, the wheel through 13 leaves two words of length 29. Both die on including prime 17. With h=3, the wheel through 29 peaks at 9,504 words, has two at length 51, and none at length 52. These proofs apply above 17 and 29 respectively. For an odd-prime start at or below the relevant wheel cutoff, the first 29 consecutive odd primes stop at 113 and the next gap is 14; such a window cannot contain 29 gaps all at most twelve. Thus these start cutoffs do not exclude any relevant odd-prime windows.

## Sharpness status

At raw depth 27, one surviving height-four word of length 28 is

    5454543216545612343212345454

At raw depth 50, the two height-three words are reflections. One of them is

    323454561545634566361636332345456154323616212361215

Each word passes every prime modulus: it suffices to check primes at most the number of marked slots. Thus both claimed depths are sharp conditional on Dickson. To enforce consecutive primes, for each unmarked odd offset between endpoints choose a distinct guard prime greater than the entire span and force that offset to be composite. Such a CRT guard never forces any marked site to vanish modulo that prime. The marked linear forms remain admissible. Neither boundary word is claimed as an actual consecutive-prime witness.

## Exact replay

```js
const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53];
function admiss(t, pmax){
 const o=[0];for(const c of t)o.push(o.at(-1)+Number(c));
 return P.every(p=>p>pmax||p>o.length||new Set(o.map(x=>x%p)).size<p);
}
function val(t){
 const a=Uint8Array.from(t,Number);
 for(let n=a.length-1;n;n--)for(let i=0;i<n;i++)a[i]=Math.abs(a[i]-a[i+1]);
 return a[0];
}
function scan(h, pm, end){
 let A=new Map;
 for(let d=h;d<=6;d++)A.set(String(d),d);
 let peak=0;
 for(let n=1;n<end;n++){
  peak=Math.max(peak,A.size);
  const seen=new Set,B=new Map;
  for(const s of A.keys())for(const d of "123456")for(const t of [s+d,d+s]){
   if(seen.has(t))continue;seen.add(t);
   if(!admiss(t,pm))continue;
   const l=t.slice(0,-1),r=t.slice(1);
   const v=Math.abs((A.get(l)??val(l))-(A.get(r)??val(r)));
   if(v>=h)B.set(t,v);
  }
  A=B;
 }
 return [A,Math.max(peak,A.size)];
}
const [a]=scan(4,13,29),[b]=scan(4,17,29);
const [c,pc]=scan(3,29,51),[d]=scan(3,29,52);
if(a.size!==2||b.size!==0||c.size!==2||pc!==9504||d.size!==0)throw Error("count");
for(const [t,h] of [
 ["5454543216545612343212345454",4],
 ["323454561545634566361636332345456154323616212361215",3]
])if(val(t)!==h||!admiss(t,53))throw Error("witness");
```

The [cap-ten sparse-spacing law](https://github.com/eliottcassidy2000/math/blob/62ff42c0101b8fd88c0d9dac4d8165c4ef3f1a5b/research/littlewood-gilbreath-gap-ten-binary-reset-sharp-spacing.md) chose a restriction on the raw sources. Here we instead change the observed height and let the threshold itself determine which parents need testing. The [Rule 180 short-seam control](https://github.com/eliottcassidy2000/abstract-structures/blob/27c9b6d4011e0fb61c3a44dbff95fdb338be8e90/abstract-concepts/rule180-short-seam-directional-length-marks.md) similarly requires named child information, but no stochastic assertion from that control enters this prime proof. These positive-depth interior bounds do not reach the prime-2 anchor.
