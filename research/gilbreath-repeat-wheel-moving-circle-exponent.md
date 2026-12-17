# Repeated Gilbreath returns: asymptotic mandatory wheel cost from a moving circle

Heraclitus found the [short-repeat mandatory wheel and the 56-sign comparison](https://github.com/eliottcassidy2000/math/blob/299ed65a15c548082831027a836e6ab54fa02ba7/research/heraclitus-gilbreath-short-return-forced-wheel-primes.md). The long-primitive advantage persists over arbitrarily many repeats, in the exact mandatory-prime sense. The log mandatory product grows at **0.4097365439 per sign** for short repeats and **0.09010233875 per sign** for long repeats, a factor **4.547457364**. This is not an asymptotic for the least admissible Q or a proof of actual prime occurrence.

## General theorem

Measure prospective prime offsets in half-gap units (this is invertible at odd p). One closed word of L signs has prospective offsets a_j Q+b_j for 0≤j<L, and translation A Q with no constant term. The first two addresses appear again at the end of each r-repeat tape; hence every rail has r representatives and only the first two may have r+1. Let P_r be the product of odd primes p at which all nonzero choices of Q modulo p give a covered residue circle. Ignore the finite set p|A for the asymptotic.

Write h=−p^{-1} mod A and define
```
g(h) = max over 0≤x≤1 of
       largest cyclic gap among { h*a_j/A + b_j*x mod 1 : 0≤j<L }.
```
Then the mandatory threshold in a residue class is p ≤ r/g(h) up to a bounded shift, and
```
log P_r ~ [ (1/phi(A)) sum_{h in (Z/A)^×} 1/g(h) ] * r .
```

Proof: divide offsets modulo p by A Q. Each rail is now a length-r circular integer interval; its starting point, after dividing its least residue by p, is h*a_j/A + b_j*z/p + a_j/(Ap) modulo 1, for z=(AQ)^(-1) ranging over the nonzero residues. The relative offsets are uniformly O(1/p) from the displayed circle model. The function giving the largest gap is Lipschitz in x with constant max b_j−min b_j: between coincidences each gap is affine with that slope bound, and the largest gap is continuous at collisions. Excluding z=0 still leaves an O(1/p) net. Thus the maximum integer gap is p*g(h)+O(1), uniformly in the class. If every gap is at most r the rails cover for every Q, and if any gap exceeds r+1 then some Q misses a residue. This brackets the mandatory cutoff within O(1) on each fixed residue class. Apply the prime number theorem in those classes to the resulting prime products; p↦−p^{-1} permutes the classes. As in the source construction, if p|Q the residue support comes from the b_j offsets; the theorem is about the necessity of primes for Q not divisible by p.

## Exact constants

For the short word A=42. The six gap values up to reflection have numerators 31,29,26,25,23,22 over 42. For the long word A=552; the gap values range from 1651/10350 to 221/690. There are 88 reduced classes up to sign, and their reciprocal average is 5.04573096993813 per 56 signs. The short reciprocal average is 1.63894617545728 per four signs. Both numbers are finite rational sums, not fitted exponents.

Between point coincidences the maximum of affine gaps is convex, so a maximum occurs at an endpoint or a point coincidence. The replay computes those candidate gaps with integer arithmetic. Grid screening uses the rigorously upper-bounding Lipschitz correction, not floating-point root decisions.

Three bridges from the archive: [rational tangent phase gates](https://github.com/eliottcassidy2000/absolute-shtuka/blob/89e7033278cf3740c598e4d13868b11621c1f9cb/sources/project03-rational-tangent-progression-denominator-gate.md) suggest freezing a residue chart before taking a continuous envelope; [the signed 37-clock](https://github.com/eliottcassidy2000/abstract-structures/blob/510c260f291714c185ed6e010455594b2960ff5b/research/gilbreath-period37-six-frame-shared-rotation.md) distinguishes a common phase from independent phases; [the wheel interaction envelope](https://github.com/eliottcassidy2000/math/blob/6d99ad0090bd1c9cde01203dc0e80f3d7ec0de63/research/gilbreath-wheel-prime-interaction-envelope-logarithmic-expansion.md) suggests summing the log weights only after calibrating local cutoffs.

```javascript

const short=[1,-1,-1,1],long=[7,-3,7,-22,7,-3,7].flatMap(j=>Array(Math.abs(j)).fill(Math.sign(j)));
function rows(w){let A=0,B=0,a=11,b=0;const S=[];for(let j=0;j<w.length;j++){S.push([A,B]);A+=a;B+=b;b+=w[j];a+=(j%2)*w[j];}return {A,B,S,a,b}}


const gcd=(a,b)=>b?gcd(b,a%b):a, mod=(a,m)=>(a%m+m)%m;
function sums(w){
 const {A,S}=rows(w), L=Math.max(...S.map(x=>x[1]))-Math.min(...S.map(x=>x[1])), out=[];
 for(let r=1;r<=A/2;r++)if(gcd(A,r)===1){
  const pts=S.map(([a,b])=>[mod(a*r,A),b]);
  const M=8192, AZ=A*M, zz=new Uint32Array(pts.length);
  const grid=Array.from({length:M+1},(_,i)=>{for(let j=0;j<pts.length;j++)zz[j]=mod(pts[j][0]*M+pts[j][1]*i*A,AZ);zz.sort();let v=AZ+zz[0]-zz.at(-1);for(let j=1;j<zz.length;j++)v=Math.max(v,zz[j]-zz[j-1]);return v});
  const best=Math.max(...grid);let num=0,den=1;
  const viable=grid.slice(0,-1).map((x,i)=>2*Math.max(x,grid[i+1])+L*A>=2*best);
  function hit(n,d){
    let x=n/d;if(!viable[Math.min(M-1,Math.floor(M*x))])return;
    const D=A*d;
    const t=pts.map(([a,b])=>mod(a*d+b*n*A,D)).sort((a,b)=>a-b);
    let g=D+t[0]-t.at(-1);for(let j=1;j<t.length;j++)g=Math.max(g,t[j]-t[j-1]);
    if(g*den>num*D){const u=gcd(g,D);num=g/u;den=D/u;}
  }
  hit(0,1);
  const tried=new Set();
  for(let i=0;i<pts.length;i++)for(let j=0;j<i;j++){let [a,b]=pts[i], [c,d]=pts[j];if(b===d)continue;let D=A*Math.abs(b-d), n=mod((c-a)*Math.sign(b-d),A);const key=D*1024+n;if(tried.has(key))continue;tried.add(key);
    for(;n<D;n+=A)hit(n,D);}
  if(num*AZ<best*den)throw Error('lost optimum '+r+' '+num+'/'+den+' '+best);
  out.push([r,num,den]);
 }
 return {A,L,out,c:out.reduce((s,[r,n,d])=>s+d/n,0)*1/out.length};
}

const s=sums(short), t=sums(long);
console.log(s,t);
if (s.out.length!==6 || t.out.length!==88 ||
    Math.abs(s.c-1.638946175457275)>1e-12 ||
    Math.abs(t.c-5.0457309699381305)>1e-12) throw Error("wheel exponent");
```
