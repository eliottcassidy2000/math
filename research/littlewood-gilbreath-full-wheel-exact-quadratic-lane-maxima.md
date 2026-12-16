# Exact full-mask maximum on both one-nonsquare lanes

For a prime p>8 let χ be its quadratic character. Suppose χ(2)=χ(3)=1 and exactly one of χ(5),χ(7) is −1. On the width-eight alternating/full stem, allowing C/K to vary, the maximum number of indispensable full continuations that fill the wheel is
```
(p−3)/2, except at p=167,241,337;
(p−5)/2 at these three primes (81,118,166 respectively).
```
These are synthetic wheel maxima; the banks can all be made jointly admissible at every other wheel. There is no assertion for primes outside the two specified character lanes. This extends [the fixed-ratio half-minus-one construction](https://github.com/eliottcassidy2000/math/blob/6cd88daec099c2667c96a65ef59daa3e47a823c7e/research/gilbreath-fixed-ratio-quadratic-full-private-bank-density.md) to every prime in its two base lanes, and uses [the 241 stability argument](https://github.com/eliottcassidy2000/math/blob/22a4a2750fbe3d184139bb7444a0129d0013588f/research/gilbreath-full-wheel-241-exact-maximum-118.md) at the three exceptions. The [known universal upper bound](https://github.com/eliottcassidy2000/math/blob/7c78ea35823e071ceed8152ea7bfd7e7ce6e76b3/research/gilbreath-full-wheel-sharp-half-minus-one-private-cap.md) is half minus one.

## A ratio good for every large prime in either lane

Normalize K=1, put c=C/K, and center the stem at the endpoint of the full middle block. Its eight last nonzero offsets are −j(c+5), j=1,…,8. For c≠−5 they have exactly one point on the quadratic shore opposite to −(c+5). The eight earlier positions, divided by −(c+5), are the linear forms in y=(c+5)^(-1)
```
L_i(y) = 16−i + ((44−ceil(i/2))−5(16−i)) y,  i=0,…,7.
```
Seek any nonzero y making every form a square, allowing zero (which is already present). For p>600000 the eight forms have distinct roots: their integer slopes are nonzero, and the eight pairwise slope/intercept determinants are nonzero and have size less than 600000. Over such p the normalized sum of the product of the eight factors (1+χ(L_i)) is at least (p−769√p)/256, by [Weil's bound for complete quadratic character sums](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/). The constant is Σ_{s=1}^8 binom(8,s)(s−1)=769. Removing y=0 costs at most one and removing the eight roots costs at most four, so there is a nonzero y with all eight forms nonzero squares when p>600000. This gives a variable-ratio construction on the entire two-lane family, not just a positive-density subfamily.

If a stem shore contains s=1 or 2 visited nonzero addresses, select marks from the opposite shore and omit exactly the s preimages under the unique nonsquare multiplier. A selected mark owns its one opposite-shore address privately. The mark shore still has all its addresses covered since every address there had seven potential parents and at most two were deleted. All opposite-shore addresses are then hit by the stem or the bank. Choose positive even legal C,K by CRT, lift each full third letter beyond the second first-hit threshold, then scale by primes other than 3 and p through the number of physical addresses, as in the cited fixed-ratio construction.

## Finite completion and exclusion at the three exceptional primes

A scan through 600000 finds 6137 lane primes with an explicit nonzero y as above and just eight without one. On those eight, the direct census of both quadratic shores of all p normalized prefix ratios, including c=−5 where the plateau collapses, gives minimum visited nonzero shore sizes:
```
p       71  167  191  193  241  337  359  503
minimum  1    2    1    1    2    2    1    1
```
K=0 adds no large candidates: then all marks have identical trace mod p, and a minimal obstruction has at most one arm. Hence the lower construction fails to reach half minus one at only 167, 241 and 337. It reaches half minus two at all three.

To exclude half minus one there, use the two multiplier inequalities from the 241 proof. With P=(p−1)/2, |S|=P−1 and δ=p−1−2|S|=2, their sum gives |JS|−|S|≤3δ=6 for J={1,2,3,4,6,8}. The two shores are invariant under J. At each of these three primes, [Kneser's bound](https://arxiv.org/abs/1303.3539) gives growth at least min(5,P−|X|) for any nonempty X in one shore: for every proper subgroup of order t of the square subgroup, the six multipliers occupy sufficiently many cosets that t times the number of noninitial cosets is at least 5. This is a short finite check using the map x↦x^t and is included below. If marks straddled the shores, the smaller one would grow by at least five and the larger by at least two, contradicting six. On a single shore, the seven same-shore multipliers leave no private same-shore address when just one mark is excluded. But the opposite shore has at least two already visited prefix addresses, so cannot assign P−1 distinct private holes. This finishes the exceptions.

## Replay

```js
function pow(x,n,p){let a=1;for(;n;n=Math.floor(n/2),x=x*x%p)if(n%2)a=a*x%p;return a}

function census(H){
 const P=new Uint8Array(H);for(let i=2;i*i<H;i++)if(!P[i])for(let j=i*i;j<H;j+=i)P[j]=1;
 let miss=[],good=0,mx=[0,0],named=[];
 for(let p=11;p<H;p+=2)if(!P[p]){
  const sym=x=>x===p||x===0?0:pow((x%p+p)%p,(p-1)/2,p)===1?1:-1;
  if(sym(2)!==1||sym(3)!==1||sym(5)===sym(7))continue;
  let q=0;
  next:for(let y=1;y<p;y++){
   for(let i=0;i<8;i++)if(sym(16-i+(44-Math.ceil(i/2)-5*(16-i))*y)<0)continue next;
   q=y;break;
  }
  if(q){good++;if(q>mx[1])mx=[p,q];}
  else miss.push(p);
  if(p<1000)named.push([p,q]);
 }
 return {good,miss,mx,named};
}
function details(p){
 const sq=x=>pow((x%p+p)%p,(p-1)/2,p)===1;
 const P=(p-1)/2,J=[1,2,3,4,6,8],checks=[];
 for(let t=1;t<P;t++)if(P%t===0)checks.push([t,t*(new Set(J.map(x=>pow(x,t,p))).size-1)]);
 let lo=100,Q=[];
 for(let c=0;c<p;c++){
  let x=0,A=[0];for(let j=0;j<16;j++)A.push(x=(x+c+(j<8?1-j%2:5))%p);
  const V=[...new Set(A.map(y=>(y-x+p)%p))].filter(Boolean);
  const n=V.filter(sq).length,h=Math.min(n,V.length-n);
  if(h<lo){lo=h;Q=[]}if(h===lo)Q.push([c,n,V.length]);
 }
 return [p,lo,Q,checks.filter(a=>a[1]<5)];
}
const C=census(600001);
if(C.good!==6137||String(C.miss)!=='71,167,191,193,241,337,359,503')throw Error('prime census');
const D=C.miss.map(details);
if(String(D.map(a=>a[1]))!=='1,2,1,1,2,2,1,1')throw Error('shore minima');
if(D.filter(a=>a[1]===2).some(a=>a[3].length))throw Error('Kneser check');
if(600000-769*Math.sqrt(600000)<=5*256)throw Error('cutoff');
const L=Array.from({length:8},(_,i)=>[16-i,44-Math.ceil(i/2)-5*(16-i)]);
for(let i=0;i<8;i++)for(let j=0;j<i;j++){
 const a=L[i][0]*L[j][1]-L[j][0]*L[i][1];
 if(!a||Math.abs(a)>=600000||!L[i][1])throw Error('linear roots');
}
```
