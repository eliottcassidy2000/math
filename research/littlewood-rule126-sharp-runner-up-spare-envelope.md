# The spare-read plateau has a sharp runner-up gap

For the [Rule 126 fixed-offset limiting envelope](https://github.com/eliottcassidy2000/math/blob/3c80853373b77f3af5c52829940269bf633ba50d/research/littlewood-rule126-two-spare-offset-bank-tail.md), adding arbitrary reads cannot make a nonoptimal bank arbitrarily close to optimal. At every fixed outlier count e≥1 and every fixed read count m≥2e+4, the **least strictly suboptimal cost** is

    r^(2e−2) G({1,2,4}) ≈ r^(2e−2) · 3.05821.

The optimum is r^(2e−2) G({2,3,8}) ≈ r^(2e−2) · 2.99107, so the relative gap is about 2.245%. At e=1 every runner-up consists of the six offsets {0,1,2,3,4,8}, optionally 12, and any needed distinct offsets ≥13. For larger e, shift by s=2e−2 and prepend 0,…,s−1. This is a statement about the adversarial fit envelope for the fixed public Rule 126 orbit, not observed errors or Rule 30.

## Proof

Use the shared-set cost H_q(B)=max over q-sets S⊂B of min over triples T⊂S of G(T), with q=m−2e, and G(T)=sum of r^v divided by the product of the two gaps from v. Start with e=1. A common translation multiplies the cost by a power of r; a missing zero therefore puts the bank above the runner-up (r times the minimum already exceeds it). For an oldest offset M≥13, every triple using M costs at least r^M/M², strictly above the runner-up. At any threshold up to the runner-up, testing q-sets is equivalent to removing M and testing (q−1)-sets: extend every (q−1)-set by M for necessity; every q-set contains at least q−1 old reads for sufficiency. The same argument maintains the exact active triple. Strip older offsets this way until none remain or only five reads remain; five cannot reach the runner-up by the [minimum-budget theorem](https://github.com/eliottcassidy2000/math/blob/72fbc363af5bffaa40b1e0b35e212af04ed04822/research/rule126-one-outlier-optimal-five-depth-bank.md) (cost above 3.46). For the at-most-12 remainder, discard the [known optimal family](https://github.com/eliottcassidy2000/math/blob/a92d672fdbb97e589ead64927e1995125ba2f4ec/research/rule126-fixed-outlier-banks-extra-read-plateau.md). Exact rational comparison leaves just the two stated cores (one includes 12) and the same active triple in both. All other banks are strictly worse.

Now fix q≥4 and increase size one at a time, keeping q fixed. Drop zero and let a≥1 be the smallest offset left. The tail has cost at least r^a times the previous optimum. Since r times the optimum exceeds the runner-up at the previous stage, any bank at or below the new runner-up must take a=1. Conversely, prepending zero to a translated tail preserves its cost exactly if the translated cost is at least the seed optimum. For a shared q-set containing zero, shift its initial consecutive run one step toward the first hole. Each corresponding triple cost weakly increases (cross gaps shrink and shifted weights grow); the image lies in the old tail. If the q-set itself is consecutive, use {0,1,3}, whose cost is below even the seed optimum. Old active sets are unchanged. Thus, below the claimed runner-up the tail must be optimal and the full bank optimal; at equality it must be a runner-up. This proves the full classification, without a statement about offsets that vary with fit depth.

## Exact replay at e=1

The comparison uses the same rational endpoints for r as the one-spare theorem. Positivity of coefficients makes interval evaluation monotone. (For the consecutive-set check in the induction one can use {0,1,3}; the replay below checks its bound explicitly.)

~~~js
const B=100000n,L=163203n,U=163205n;
function* C(A,k,s=0,p=[]){if(!k){yield p;return}for(let i=s;i<=A.length-k;i++)yield* C(A,k-1,i+1,[...p,A[i]])}
function G(A,r){const [k,j,i]=A.map(BigInt),a=i-j,b=j-k,c=i-k;
return [b*r**i+a*r**k*B**(i-k)+c*r**j*B**(i-j),a*b*c*B**i]}
const gt=([a,b],[c,d])=>a*d>b*c;
const sig="1,2,4", lo=G([1,2,4],L), hi=G([1,2,4],U);
function classify(A,q){let floor=false,upper=true,strict=false;for(const S of C(A,q)){
 const T=[...C(S,3)], id=t=>t.join()===sig, more=t=>gt(G(t,L),hi),less=t=>gt(lo,G(t,U));
 if(T.every(more))strict=true;
 if(T.every(t=>id(t)||more(t))&&T.some(id))floor=true;
 if(!T.some(t=>id(t)||less(t)))upper=false;
}
if(strict)return false;
if(!floor||!upper)throw Error("unresolved "+A);
return true;
}
const rng=Array.from({length:12},(_,i)=>i+1), J=[5,6,7,9,10,11];
let n=0;for(let m=6;m<=13;m++)for(const A of C(rng,m-1)){
if([1,2,3,8].every(x=>A.includes(x))&&A.some(x=>J.includes(x)))continue;
const yes=A.join()==="1,2,3,4,8"||A.join()==="1,2,3,4,8,12";
if(classify([0,...A],m-2)!==yes)throw Error("bank "+A);n+=+yes;
}
if(!gt([L**13n,169n*B**13n],hi)||!gt(G([2,3,8],L),G([0,1,3],U)))throw Error("tail or prefix");
console.log(n);
~~~
