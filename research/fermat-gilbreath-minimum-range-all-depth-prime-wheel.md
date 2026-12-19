# Minimum-range Gilbreath runs: one pulse and a sharp prime wheel at every depth

Let D be absolute adjacent differencing. Fix d≥2 and q≥2 with 3 not dividing q. Suppose a block of L consecutive entries of D^d g is positive and divisible by q, where g consists of the L+d half-gaps between actual consecutive primes greater than 3. Assume the top range is exactly q, the smallest possible. Put A=2^floor(log2 d) and M=2^v₂(d+1). Then:

* The input has exactly one exceptional half-gap. The other gaps are identical to a value b divisible by 3.
* L≤M. This is sharp at the level of admissible prime tuples, not asserted for actual consecutive primes at every d and q.
* If the prime labels exceed H+1, then b is divisible by every odd prime at most H+1, where the exact minimum forced plateau length is
```
H = ceil((d+L−1)/2)    if d=2A−1;
H = A+L−1              otherwise.
```

This extends [Shannon's exact depth-three result](https://github.com/eliottcassidy2000/abstract-structures/blob/8b9a7d8fee1814444197cfa25cad73c5a346e7d0/research/gilbreath-depth-three-minimum-range-all-signs.md) to arbitrary depth. The [sign-free variation and mass result](https://github.com/eliottcassidy2000/math/blob/2684bb31986d5d6ead24d752bb7837e5cc9355dd/research/weil-gilbreath-sign-free-variation-and-mersenne-mass.md) allows more than one pulse and has a different light-window threshold. No common comparison sign is assumed here.

## Proof

Every absolute-difference row after the first has entries in [0,q]. The last row must consist of q's, so the preceding row alternates 0 and q. Whenever a row consisting of 0's and q's contains a q, the row producing it must also take only the two extremes: one magnitude-q edge pins its two endpoints at the extremes, and every other edge either copies or switches them. There is always a magnitude-q edge to start from, because an all-zero row could not produce the given last row. Apply the same argument in the original interval [min(g),max(g)]. Thus the entire top tape is binary with levels α and α+q, and it is nonconstant.

Modulo 3 the prime labels give a walk occupying at most two residues. The increments are twice the two gap levels and are distinct modulo 3. If both are nonzero, the walk must alternate the two increments: there is only one nonzero move from each of the two allowed residues. That gives an alternating binary tape, which reaches zero by depth two. Thus one increment must be zero. There cannot be two occurrences of the other increment, since two nonzero jumps of the same residue already visit all three states. The tape therefore has exactly one exceptional gap, and its ordinary level b is a positive multiple of 3.

After translating by b and ignoring the sign of the one pulse, unsigned differencing is XOR on 0 and q. A window with the pulse at offset j has output q iff the binomial coefficient C(d,j) is odd, equivalently j is a binary submask of d. If the exceptional gap has index s (zero-based from the start of the tape), the L offsets form [s−L+1,s]. In the submask row of d, the longest contiguous block of ones has M positions: the v₂(d+1) trailing one-bits are free, and the next bit is zero unless all bits are ones. This proves L≤M.

The ordinary plateaus have lengths s and d+L−1−s. If d=2A−1, every offset is legal and the maximum of the two lengths can be minimized at the center, giving H. Otherwise write d=A+r with r<A−1. The allowed offsets lie in [0,r]∪[A,A+r], with a nonempty hole in between. So s≤r or s≥A+L−1, and the longer plateau has at least A+L−1 entries. Both inner block endpoints are attainable: the final M offsets ending at r are submasks, as are the first M offsets beginning at A. This proves the plateau bound with equality on appropriate tapes.

A plateau of ℓ−1 equal gaps gives ℓ successive prime labels in arithmetic progression. If ℓ is an odd prime, and every label exceeds ℓ, their step 2b must be divisible by ℓ; otherwise one label is zero modulo ℓ. Apply this through H+1. For sharpness at the level of admissibility, choose a legal pulse position and b divisible by all primes at most d+L+1, with pulse +q. For each of these odd primes the offsets occupy at most two residue classes, and at 2 they occupy one. Larger primes cannot be exhausted by the finite list of d+L+1 offsets. This is an admissible list of offsets, not a proof of prime realization or of consecutive-prime realization.

## Consequences and finite replay

At d=4 even a single minimum-range output requires a plateau of length at least four and hence b≥15 once labels exceed 5. The sieve finds an actual example, b=15, q=5, between 9,843,019 and 9,843,179. At d=7 the maximal length eight requires b≥105, so it cannot occur in the sieve prefix, where the largest half-gap is 77. At every d≥8 even one output requires an ordinary plateau of length at least eight, hence b≥105 for labels above 7. Immediate early starts at 5 and 7 already contain more than two gap values within the first nine gaps. Thus this entire finite prime prefix has no minimum-range window at any d≥8. The d=3 longest run is the previously known length four; selected-depth counts of qualifying **single** cells at d=2 through 7 are 29,591; 5,640; 1; 0; 0; 0 (q≥2). These are not statements about larger top ranges, about 3 dividing q, or about the leading-1 conjecture.

```js
const P=15485863, cs=new Uint8Array((P+1)>>1);
for(let p=3;p*p<=P;p+=2)if(!cs[p>>1])for(let x=p*p;x<=P;x+=2*p)cs[x>>1]=1;
const ps=[],g=[];let last=0,peak=0;
for(let p=3;p<=P;p+=2)if(!cs[p>>1]){ps.push(p);if(last){const x=(p-last)/2;g.push(x);peak=Math.max(peak,x);}last=p;}
const fold=a=>{while(a.length>1)a=a.slice(1).map((x,j)=>Math.abs(x-a[j]));return a[0]};
const out=[];
for(const d of [2,3,4,5,6,7,8,11,15,31]){
 let count=0,best=0,witness=null,run=0,prev="";
 const M=((d+1)&-(d+1));
 for(let i=1;i+d<g.length;i++){
   let b=0,x=0,h=-1,bad=false;
   for(let j=0;j<=d;j++){
     const a=g[i+j];
     if(a%3===0){if(b&&b!==a){bad=true;break;}b=a;}
     else if(h>=0){bad=true;break;}
     else {h=j;x=a;}
   }
   if(bad||h<0||!b||Math.abs(b-x)<2||(h&d)!==h){run=0;prev="";continue;}
   const q=Math.abs(b-x);if(fold(g.slice(i,i+d+1))!==q)throw Error("Pascal");
   count++;
   const key=[i+h,b,x].join(":");
   run=key===prev?run+1:1;prev=key;
   if(run>M)throw Error("run cap");
   const s=i-run+1, plateau=Math.max(i+h-s,i+d-i-h), w=plateau+1;
   for(const l of [3,5,7,11,13,17,19,23,29,31])if(l<=w&&ps[s]>l&&b%l)throw Error("wheel");
   if(run>best){best=run;witness=[ps[s],ps[i+d+1],b,x,q];}
 }
 out.push({d,M,count,best,witness});
}
console.log({P,peak,out});
```
