# Two anchors let one Paley histogram recover trace and rational two-torsion jointly

[The projective histogram inversion](https://github.com/eliottcassidy2000/math/blob/be202a30852225a0109722ea9cc7987d152a3629/research/projective-paley-anchor-histogram-inversion.md) recovers two one-variable laws from a split reference. A different, **two-anchor** sample recovers a joint law. Fix infinity as a branch point, then require the marked finite fiber at 0 to be unramified and normalize it to split. For fixed odd q, the resulting exact trace histogram recovers the joint distribution of the ordinary trace and the number of rational points of order dividing two in the uniform monic squarefree cubic family. This is finite-field data, not a rank algorithm.

## Integer inversion

For monic squarefree f, let a=−Σχ(f(x)), r be its number of rational roots, and h=r+1=|E_f(F_q)[2]|. Put A(t)=number of cubics with a=t and H(t)=sum of h on those cubics. Let D(t) count only cubics with f(0)≠0, after replacing their trace by χ(f(0))a. The equation
```
q D(t) = (q+1−t) A(t) − H(t)
```
holds also at zero. Indeed, translation permits averaging the reference over q finite addresses. A curve of trace t has (q−r−t)/2 split unramified finite fibers and a curve of trace −t has the same number of nonsplit unramified finite fibers. Twist symmetry identifies the two ordinary trace distributions while preserving r: for nonsquare u, the monic substitution u^(−3)f(ux) reverses a and preserves root count. At t=0 every unramified fiber contributes and the same equation holds.

Thus A(t)=q(D(−t)−D(t))/(2t) at nonzero t; recover the zero atom from ΣA=q²(q−1). Then H(t)=(q+1)A(t)−q(D(t)+D(−t))/2. If t is odd then the group order is odd and all mass has h=1. If t is even, h can only be 2 or 4. Their counts are 2A−H/2 and H/2−A, respectively. This includes t=0, so no torsion information is lost in its bin. If given normalized rather than integer histogram, multiply by the known eligible sample size (q−1)(q²−q+1).

## The different skew of the double-anchored law

The monic cubic fourth moment is 2q²−3−1/q, also obtained in [Heraclitus's projective calculation](https://github.com/eliottcassidy2000/math/blob/3b8e283ece6e08e69e9c4f19be94b5c533aa7c45/research/heraclitus-elliptic-projective-paley-branch-flag-full-law-fourth-moment.md). For a direct check, expand the fourth power over all monic cubics. The all-equal and paired-site terms contribute q³(q−1) and 3q²(q−1)³; odd unpaired terms on two or three sites vanish by independent uniform coefficient evaluation. Four distinct sites give −q per ordered quadruple: Lagrange interpolation constrains their scaled values to sum to one, the scale product is a square, and summing the two paired quadratic characters gives −q. More explicitly the two-value sum at total s is χ(−1)(q−1) for s=0 and −χ(−1) otherwise, and its convolution at one is −q. Removing the repeated-root contribution q(q−1) and dividing by q²(q−1) gives the moment.

Summing t³ times the integer identity above gives q Σ t³D(t)=−Σ t⁴A(t). Therefore the third moment after **both** anchors is −(2q³−3q−1)/(q²−q+1). It differs from [Euler's one-reference projective skew](https://github.com/eliottcassidy2000/math/blob/2993bc9eff3751c3dcb6b1b9faa14b45bab6a4aa/research/euler-elliptic-all-orbit-anchored-third-moment.md) because a rational branch has also been prescribed at infinity.

The earlier [five-type moment card](https://github.com/eliottcassidy2000/abstract-structures/blob/42a06ba9e0c70dec42cdae848a552c03408f0661/abstract-concepts/anchored-paley-first-moment-reads-five-branch-types.md) motivates the branch-count mark; the orthogonal even/odd decomposition is the same observation as in the [marked K₄ XOR atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/marked-k4-xor-and-gilbreath-even-block-restart.md). The divisor-board distinction between a weighted boundary and a retained lattice explains why the support sizes 1,2,4 matter here: without the parity restriction one conditional mean would not determine a multi-valued law.

```js
function check(q){
 let C=Array(q).fill(-1);C[0]=0;for(let i=1;i<q;i++)C[i*i%q]=1;
 const raw=new Map(),ref=new Map();const add=(D,k,n=1)=>D.set(k,(D.get(k)??0)+n);
 let m=0,n=0,V=0,T=0;
 for(let a=0;a<q;a++)for(let b=0;b<q;b++)for(let c=0;c<q;c++){
  let S=0,r=0,ok=true;
  for(let x=0;x<q;x++){const h=((x+a)*x*x+b*x+c)%q;if(!h){if((3*x*x+2*a*x+b)%q===0){ok=false;break;}r++;}S+=C[h];}
  if(!ok)continue;n++;V+=S**4;add(raw,[-S,r+1].join());if(c){const Y=-C[c]*S;add(ref,Y);T+=Y**3;m++;}
 }
 let N=0,O={};for(let t=-q;t<=q;t++){
  if(!t)continue;const z=q*((ref.get(-t)??0)-(ref.get(t)??0))/(2*t);if(!Number.isInteger(z)||z<0)throw Error([q,t,z]);O[t]=z;N+=z;
 }O[0]=n-N;
 for(let t=-q;t<=q;t++){
   const A=O[t],H=(q+1)*A-q*((ref.get(t)??0)+(ref.get(-t)??0))/2;
   const r=t%2?[A,0,0]:[0,2*A-H/2,H/2-A];
   if([1,2,4].some((h,i)=>(raw.get([t,h].join())??0)!==r[i]))throw Error([q,t,r]);
 }
 if(V*q!==n*(2*q**3-3*q-1)||T*q!==-V||m!==(q-1)*(q*q-q+1))throw Error("moment");
 return [q,n,m,V,T];
}
for(const q of [3,5,7,11,13,17,19,23,29,31,37])console.log(check(q));
```
