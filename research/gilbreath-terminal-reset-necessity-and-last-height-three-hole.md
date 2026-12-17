# The terminal reset inequality is necessary for a complete interval

Use the fixed right-edge entries c₀,…,c_(d−1) in [Erdős's actual-prefix appendix](https://github.com/eliottcassidy2000/math/blob/86af65ed470e68d5c3633e74d04f8a54315475a8/research/gilbreath-anchored-terminal-reset-interval-and-single-marked-eight-bit-test.md). Assume c₀ odd, c₁,…,c_(d−2) nonnegative even, and c_(d−1)=1. Test all odd q≥c₀, not just primes. Write S=Σc_i. The suffix-completeness inequalities are **necessary and sufficient** for the *whole interval* q≤S+1 to reset to one. They need not be necessary for an individual endpoint to reset.

More precisely scan the inner suffix backwards, beginning with radius R=2 and moving from i=d−2 toward i=1. Until the first failure, update R by adding c_i whenever c_i≤R. If that scan first fails at c_i>R, the largest odd q≤S+1 whose apex is not one is exactly

    q_bad = S+1 − 2(R+1),    apex(q_bad)=3.

In particular the top R+1 odd positions through S+1 are all safe even if the full interval fails. Testing the new actual prime against this smaller top interval can salvage a prefix with a failed suffix inequality; it does not prove that the prime always lies in one of the safe bands.

The concurrent [all-cap inverse formula](https://github.com/eliottcassidy2000/math/blob/318c73e128ab7c7c03836aa1eb830653570eafb1/research/gilbreath-anchored-reset-exact-last-hole-and-height-envelope.md) generalizes the last-hole location to arbitrary odd caps and distinguishes q=c₀ from strictly increasing appends. Here the additional claims are the exact height-three label at the cap-one hole and the extended anchored census below.

## Why a hole cannot be filled by outer folds

Read the composable maps f_c(x)=|x−c| from inside out. The last f₁ sends even inputs 0 and 2, and only those, to one. For an exact good even interval [0,R], the next inverse through f_c is the even interval [max(0,c−R),c+R]. When c≤R there is no hole. At the first violation c>R the largest new hole is c−R−2. Its image under f_c is R+2. Every downstream subtraction on input R+2 then stays nonnegative because the downstream sum is R−1, so the missed value yields height three.

Once the good set has top T and largest hole h within [0,T], pulling back through another f_c gives good-set top c+T and largest hole c+h. Indeed every input above c+h and at most c+T maps to a formerly safe value, whereas c+h maps exactly to h. This uses the actual address of the hole, not a parity image or an eventual meeting. The final outer c₀ acts as translating the even input into odd q≥c₀. Both top and largest hole have received the same translations, so their distance is (c+R)−(c−R−2)=2(R+1). The height at the propagated hole remains three. Beyond S+1 all q give q−S by direct subtraction.

As a check on the scope, the published prime-valued but skipping prefix (2,3,5,7,11,19,29) has c=(29,10,2,2,0,0,1). The inside scan has R=6 before the failure. The reset top is 45, its last internal hole is 31 at height 3, and every odd q from 33 through 45 resets. The proof does not certify any failure at the genuine prime-2 wall.

Three archive transfers: the [signed terminal edge comparison](https://github.com/eliottcassidy2000/math/blob/d9ab1a8282760ef98cebf42742ae03ef52e50d26/research/gilbreath-first-hit-endpoint-lift-sharp-dyadic-precision.md) retains the positive subtraction branch; the [curried Pascal inverse horizon](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) motivates keeping a preimage set; and the [Collatz signed-page carry chart](https://github.com/eliottcassidy2000/math/commit/75688201c54f72d7da4aa352f4cbaa100a823fca) illustrates why a marked representative can retain information that a wrapped endpoint does not. Here the maximal hole is an exact reusable mark of the composite, unlike a residue checksum.

~~~js

function val(c,q){for(const x of c)q=Math.abs(q-x);return q;}
function certify(c){
 if(c.at(-1)!==1||c[0]%2!==1||c.slice(1,-1).some(x=>x%2))throw Error("parity");
 const S=c.reduce((s,x)=>s+x,0),top=S+1;let R=2;
 for(let i=c.length-2;i>=1;i--){
  if(c[i]>R)return {top,last:top-2*(R+1),i,R};
  R+=c[i];
 }
 return {top,last:null,i:null,R};
}
for(let n=2;n<=8;n++)for(let code=0;code<5**(n-2);code++){
 let z=code;const c=[29];for(let i=1;i<n-1;i++,z=Math.floor(z/5))c.push(2*(z%5));c.push(1);
 const a=certify(c);let last=null;for(let q=c[0];q<=a.top;q+=2)if(val(c,q)!==1)last=q;
 if(last!==a.last||(last!==null&&val(c,last)!==3)||val(c,a.top+2)!==3)throw Error(JSON.stringify({c,a,last}));
}
const x=certify([29,10,2,2,0,0,1]);
if(x.top!==45||x.last!==31||x.R!==6)throw Error("example");

~~~

## Extended anchored census

The full reset certificate and the endpoint inequality both pass at every genuine append depth 2 through 56,542, ending at prime 699,967 (in the sieve through 700,000). Once the backward radius reaches the largest prime gap already in the prefix, no earlier off-wall edge can fail: absolute differences on the nonnegative off-wall gap triangle never exceed their original maximum. Thus at most 159 entries of the backward list were examined per tested prefix; the longest test was for the append of 671,501. The exact forward right-edge update still uses quadratic time. This extends a finite check, not either of the all-height inequalities.

~~~js
const N=700001,C=new Uint8Array(N);
for(let p=2;p*p<N;p++)if(!C[p])for(let q=p*p;q<N;q+=p)C[q]=1;
const P=[];for(let p=2;p<N;p++)if(!C[p])P.push(p);
let R=new Int32Array(P.length),T=new Int32Array(P.length);
R[0]=2;let gapmax=1,sum=2,maxScan=[0];
for(let d=1;d<P.length;d++){
 if(d>=2){
  let a=2,i=d-2;
  for(;i>=1&&a<gapmax;i--){if(R[i]>a)throw Error("suffix at "+d);a+=R[i];}
  const scans=d-2-i;if(scans>maxScan[0])maxScan=[scans,d,P[d]];
  if(P[d]>sum+1)throw Error("endpoint at "+d);
 }
 let x=P[d];T[0]=x;sum=x;
 for(let j=1;j<=d;j++){x=Math.abs(x-R[j-1]);T[j]=x;sum+=x;}
 if(x!==1)throw Error("wall at "+d);
 [R,T]=[T,R];gapmax=Math.max(gapmax,P[d]-P[d-1]);
}
if([P.length,P.at(-1),...maxScan].join()!=="56543,699967,159,54422,671501")throw Error("census");
~~~
