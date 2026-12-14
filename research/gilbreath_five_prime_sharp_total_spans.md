# Sharp total spans for capped five-prime residue collisions

The [minimum-width result](https://github.com/eliottcassidy2000/math/commit/4d9b19e6e942f69c69c9c9091655beb768c294bc) reduces the problem to four positive half-gaps in each window. The [largest-gap theorem](https://github.com/eliottcassidy2000/math/commit/cc6f2d40b91ca8ea712f38999a6c9f443da96836) minimizes the largest **individual** half-gap. Here we minimize the larger **total physical span**.

Let the ordered residues of the windows match modulo M=2m, with m a power of two and m≥8. Require the penultimate row of each half-gap triangle to belong to {0,2}², with opposite apices 0 and 2. For five consecutive primes above 5 the larger span is at least

    2M+8  at M=16;
    2M+16 at M≥32.

The bound is attained by the verified pairs below at M=16,32,64. It is sharp among admissible shapes at every indicated modulus; realization at arbitrary precision is conditional on Dickson.

## Finite certificate for the infinite exclusion

This sharpens the [earlier span barrier](https://github.com/eliottcassidy2000/math/commit/2792fe483b804803cb7878d3399658d3abb63bae). The two words are coordinatewise congruent modulo m, so their maximum half-gap W satisfies W≥m+1. The three first-difference heights of either word have one parity, since their adjacent distances are 0 or 2. If the heights were even, their residues modulo four would be insensitive to sign and fixed by the raw residues; the penultimate rows, hence apices, would agree. The heights are therefore odd and the raw parities alternate, so the sum S of four half-gaps is even.

Choose a word attaining W and reverse both words if necessary so that W is in its last pair of entries. Write the two outer-pair heights as H and H+e+f, with middle height H+e and e,f∈{−2,0,2}. Write b≥1 for the smaller entry of the first pair. Then

    S=2W+2b−e−f.

To exclude S≤2m+6 in *both* words, write W=m+a. The candidate parameters satisfy 1≤a≤4 and a+b≤5, independent of m. Write I=1 if the second raw entry is b+H, else I=0; write J=1 if the third is W, else J=0. The third minus the second raw entry must equal sign·(H+e), where sign=±1. Hence

    (sign+1−J+I) H = W−(1−J)(e+f)−b−sign·e.

For m≥16 the right side is positive, so denominator zero cannot work. Every candidate is therefore a rational-affine four-tuple in m with a common denominator d∈{1,2,3}. Its companion comes from adding −m, 0, or m to each coordinate: both words fit in [1,W] and W<2m. The exclusion only checks avoidance of covering all residues modulo **3** in each word; it does not need the additional mod-5 constraint. Admissibility is measured in cumulative half-gap units; doubling and translation preserve coverage modulo 3.

For completeness, the infinite part really reduces to finitely many evaluations. The four raw entries have affine constants of magnitude ≤22: the H numerator constant has magnitude ≤14, W contributes at most 4, and |e+f|≤4. Adding or subtracting m does not change those constants. All real comparisons in the certificate, including all branches of absolute differences through depth three and comparisons against the cap, are signs of affine expressions with constants of magnitude ≤178 (the depth-three coefficient absolute sum is at most eight, and the cap contributes at most two). Their nonzero slopes have magnitude at least 1/3. Thus all comparison branches stabilize for m≥1024. Integrality of H, oddness of H, and the mod-3 offsets depend only on m modulo 36, a common multiple of 6d. The six powers 2^10,…,2^15 represent the recurring residues of larger powers modulo 36. Checking them plus 2^4,…,2^9 excludes all S≤2m+6. The m=8 case is instead a direct four-gap check at S≤18.

## Sharp admissible templates and actual pairs

At m=8 use (2,3,6,9) versus (2,3,6,1). At m≥16 and m≡1 mod 3 use

    (m+2,1,m+2,3) and (2,1,2,3).

Otherwise put s=m/2 and c=1 if s≡1 mod 5, and c=3 if s≡4 mod 5. Use

    (s+2,c,s+2,m+4−c) and (s+2,c,s+2,4−c).

The first differences in the last wide word are all s+2−c, while in the narrow word the last first difference is s−2+c, exactly two away. The other templates follow by the literal differences. The sums give the stated spans. Modulo 3, for the first general template the wide prefix residues lie in {0,1} and the narrow ones in {0,2}; for the second general template they avoid 2. Modulo 5, m≡1 or 4 in the first general template, and s≡1 or 4 in the second. Substituting those two residues in each formula gives at most four prefix residues. The small template can be checked directly. Modulo 2 all physical offsets are even, and primes ≥7 cannot be covered by five sites. Apply the [CRT isolation and Dickson transfer](https://github.com/eliottcassidy2000/math/commit/4d9b19e6e942f69c69c9c9091655beb768c294bc) separately to the two shapes for a fixed matching odd initial residue mod M.

Actual pairs attaining the sharp span, each verified to consist of consecutive primes:

    M=16: 10709,10711,10723,10729,10733  /  76213,76231,76243,76249,76253
    M=32: 1423,1427,1429,1433,1439       /  1524143,1524179,1524181,1524217,1524223
    M=64: 16897483,16897553,16897589,16897591,16897627
          30821387,30821393,30821429,30821431,30821467

In particular, the mod-32 optimal-span pair changes **two** half-gaps by m, while most reported residue witnesses were chosen to change only one. This is why inspecting only one changed raw coordinate would not certify the optimum. No bound at the prime-3 apex follows.

## Exact replay

```js
const sum=a=>a.reduce((s,x)=>s+x,0);
function adm(a,p){let v=0,s=new Set([0]);for(let x of a){v=(v+x)%p;s.add(v);}return s.size<p;}
function cap(a){
 const x=Math.abs(a[0]-a[1]),y=Math.abs(a[1]-a[2]),z=Math.abs(a[2]-a[3]);
 const u=Math.abs(x-y),v=Math.abs(y-z);
 return (u===0||u===2)&&(v===0||v===2)?Math.abs(u-v):-1;
}
function excluded(m) {
 const max=2*m+6;
 for(let a=1;a<=4;a++)for(let b=1;a+b<=5;b++)
 for(const e of [-2,0,2])for(const f of [-2,0,2]){
  const w=m+a,k=e+f;if(2*w+2*b-k>max)continue;
  for(const I of [0,1])for(const J of [0,1])for(const sign of [-1,1]){
   const d=sign+(1-J)+I;
   const numerator=w-(1-J)*k-b-sign*e;
   if(!d){if(!numerator)throw Error("degenerate");continue;}
   const H=numerator/d;
   if(!Number.isInteger(H)||H<1||H%2===0)continue;
   const x=[b+(1-I)*H,b+I*H,w-(1-J)*(H+k),w-J*(H+k)];
   const y=cap(x);
   if(x.some(v=>v<1||v>w)||y<0||!adm(x,3))continue;
   for(let mask=0;mask<81;mask++){
    const z=x.map((v,i)=>v+(Math.floor(mask/3**i)%3-1)*m);
    if(z.some(v=>v<1||v>w)||sum(z)>max||!adm(z,3))continue;
    if(cap(z)===2-y)return false;
   }
  }
 }
 return true;
}
for(let k=4;k<=15;k++)if(!excluded(2**k))throw Error("span exclusion");
{
 const keys=new Map(),m=8;
 for(let x=1;x<=15;x++)for(let y=1;x+y<=16;y++)
 for(let z=1;x+y+z<=17;z++)for(let w=1;x+y+z+w<=18;w++){
  const a=[x,y,z,w],v=cap(a);if(v<0||!adm(a,3))continue;
  const k=a.map(v=>v%m).join(",");
  if(keys.has(k)&&keys.get(k)!==v)throw Error("m=8 exclusion");
  keys.set(k,v);
 }
}
function witness(m){
 if(m===8)return [[2,3,6,9],[2,3,6,1]];
 if(m%3===1)return [[m+2,1,m+2,3],[2,1,2,3]];
 const s=m/2,c=s%5===1?1:3;
 return [[s+2,c,s+2,m+4-c],[s+2,c,s+2,4-c]];
}
for(let k=3;k<=25;k++){
 const m=2**k,[x,y]=witness(m);
 if(x.some((v,i)=>(v-y[i])%m)||!adm(x,3)||!adm(y,3)||!adm(x,5)||!adm(y,5))throw Error("admissibility");
 if(![0,2].includes(cap(x))||cap(y)!==2-cap(x)||Math.max(sum(x),sum(y))!==2*m+(m===8?4:8))throw Error("span example");
}
const examples=[
 [16,[10709,10711,10723,10729,10733],[76213,76231,76243,76249,76253]],
 [32,[1423,1427,1429,1433,1439],[1524143,1524179,1524181,1524217,1524223]],
 [64,[16897483,16897553,16897589,16897591,16897627],[30821387,30821393,30821429,30821431,30821467]]
];
const prime=n=>{if(n%2===0)return n===2;for(let i=3;i*i<=n;i+=2)if(n%i===0)return false;return n>=2;};
const half=s=>s.slice(1).map((x,i)=>(x-s[i])/2);
for(const [M,a,b] of examples){
 for(let p of [a,b]){let q=[];for(let i=p[0];i<=p[4];i++)if(prime(i))q.push(i);if(String(p)!==String(q))throw Error("not consecutive");}
 if(a.some((x,i)=>(x-b[i])%M)||cap(half(a))+cap(half(b))!==2||
 Math.max(a[4]-a[0],b[4]-b[0])!==2*M+(M===16?8:16))throw Error("actual example");
}
```
