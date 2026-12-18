# Actual consecutive primes realize the span-65 width-seven cubic-moment collision

The full sign tape and three exact cumulative-offset moments do **not** determine the Gilbreath apex on actual consecutive primes at width seven. The two spans are:

    1594307983, 1594307987, 1594308013, 1594308019, 1594308041, 1594308047, 1594308091, 1594308113
    2323424293, 2323424297, 2323424321, 2323424333, 2323424347, 2323424359, 2323424401, 2323424423.

Their half-offsets are respectively

    (0,2,15,18,29,32,54,65)
    (0,2,14,20,27,33,54,65).

Their first and last half-gaps are 2 and 11, and the half-span is 65. The full half-offset moment triple is **(215,9559,498461)**; the moments of the four free offsets alone are (94,2414,66364). Taking right minus left before absolute value, the exact common comparison tape, including its tie, is

    +-+-+- / --0+- / +-+- / ++- / +- / -.

The half-gap apices are **7 and 1**, respectively. Thus this realizes the same *orientation* of both sides of the [sharp span-65 admissible template](https://github.com/eliottcassidy2000/abstract-structures/blob/0ba179908232e9306a0e0a45f38888f60a5b1b1f/abstract-concepts/gilbreath-cubic-moment-tied-joint-wheel-minimum-65.md), not one side and the reflection of the other. The [earlier width-seven census through 100 million](https://github.com/eliottcassidy2000/math/blob/e72bb13d769e85f38dbca46ef75299b9a4b615d2/research/hardy-gilbreath-width-seven-actual-prime-cubic-moment-scan.md) did not reach either start. A wheel-filtered search found these starts; direct trial division below independently certifies every prime and composite in both intervals. The tied span-65 lower bound for admissible templates also applies to actual examples whose starting primes exceed the wheel primes. No claim is made about earliest starting locations across all shapes, about fully strict width-seven tapes, or about the Gilbreath wall starting at 2.

~~~js
const U=[1594307983,1594307987,1594308013,1594308019,1594308041,1594308047,1594308091,1594308113],V=[2323424293,2323424297,2323424321,2323424333,2323424347,2323424359,2323424401,2323424423];
function prime(n){
 if(n<2)return false;
 if(n%2===0)return n===2;
 for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;
 return true;
}
function test(L){
 const found=[];for(let n=L[0];n<=L.at(-1);n++)if(prime(n))found.push(n);
 if(String(found)!==String(L))throw Error("not consecutive primes");
 const X=L.map(n=>(n-L[0])/2);
 let G=X.slice(1).map((x,i)=>x-X[i]),S=[];
 while(G.length>1){const D=G.slice(1).map((x,i)=>x-G[i]);S.push(D.map(x=>x<0?"-":x>0?"+":"0").join(""));G=D.map(Math.abs);}
 return [X[1],X.at(-1)-X.at(-2),X.at(-1),[1,2,3].map(k=>X.reduce((s,x)=>s+x**k,0)),S.join("/"),G[0]];
}
const a=test(U),b=test(V),want=[2,11,65,[215,9559,498461],"+-+-+-/--0+-/+-+-/++-/+-/-"];
if(JSON.stringify(a)!==JSON.stringify([...want,7])||JSON.stringify(b)!==JSON.stringify([...want,1]))throw Error(JSON.stringify([a,b]));
~~~

## Exact separate and joint wheel addresses of this actual pair

For the **relative half-offset** histograms, the complete matching modulus list is **1, 2, 3, 4, 5, 9**. The free quartets have identical elementary coefficients except their constant terms, differing by 1080, so a matching modulus must divide 1080. Testing these divisors gives the list. Thus mod 3 and mod 5 match separately but not together mod 15.

For the **actual prime residues**, without first translating both starts to zero, the complete list is **1, 2, 3, 5, 6, 10**. The gcd of all eight elementary coefficient differences of the two monic prime polynomials is 60. Testing the divisors of 60 is therefore exhaustive. In particular mod 6 and mod 10 match separately but the common mod-30 histogram still fails. This distinguishes a matching of residues from mere agreement of the reduced polynomial coefficients.

The free half-offset quartets also give a fully marked matching-loss example. At 2, 3, 5 the separate maxima of summed valuations of matched differences are (8,8,4). Among all 24 common permutations, the unique one maximizing the product of the four differences maps (15,18,29,32) to (27,33,14,20); its differences (12,15,15,12) give valuations (4,4,2). The best common product is 32400, whereas the product of separate prime optima is 32400². Every individual difference divides 1080 (substitute an A-root into the B-polynomial), so no other prime enters this comparison.

## Exhaustive discovery census for the four minimum shapes through five billion

The independent trial-division replay below finds exactly **839** all-marked-prime placements, including four starts below 200, and **seven** that are consecutive. This search covers only the four shapes obtained from the two displayed tapes and their reflections, with last prime at most 5,000,000,000. The order of rows is A, reflected A, B, reflected B.

    A:           157 marked-only-or-consecutive placements; starts of consecutive runs: 1594307983.
    reflected A: 165 placements; no consecutive runs.
    B:           270 placements; consecutive starts: 2323424293.
    reflected B: 247 placements; consecutive starts:
                 38952037,1139571757,3060456877,4202280427,4991135167.

Hence these are the first occurrences in their respective orientations for the two shapes that gave the pair. This does not claim the earliest possible width-seven collision across all spans. Parmenides [later found the reflected A beyond this scan](https://github.com/eliottcassidy2000/abstract-structures/blob/467eaf5c3009c87902387247f2f78c7d624521e2/abstract-concepts/gilbreath-actual-prime-cubic-moment-collision-span65.md), leading to a second actual pair in that orientation.

Start n≥200 is enumerated by the exact CRT wheel for primes 2 through 17. A modular rejection at any prime ≤199 is sound since every mark is larger than that prime. Every surviving mark and every unmarked odd position in the interval is then tested by trial division. The prime division table ends only above sqrt(5e9). Odd starts below 200 are checked separately, and even starts cannot work.

~~~js
const A=[0,2,15,18,29,32,54,65],B=[0,2,14,20,27,33,54,65], refl=X=>X.map(x=>65-x).reverse();
const ps=Array.from({length:198},(_,i)=>i+2).filter(p=>{for(let i=2;i*i<=p;i++)if(p%i===0)return false;return true;});
const F=new Uint8Array(70712),L=[];
for(let p=2;p<F.length;p++)if(!F[p]){L.push(p);if(p*p<F.length)for(let j=p*p;j<F.length;j+=p)F[j]=1;}
const isPrime=x=>{if(x<2)return false;for(const p of L){if(p*p>x)return true;if(x%p===0)return false;}return true;};
function scan(X,lo,hi){
 const Q=X.map(x=>2*x), mask=new Set(Q);
 const ok=ps.map(p=>Uint8Array.from({length:p},(_,s)=>Number(Q.every(q=>(s+q)%p!==0))));
 let R=[0],W=1,j=0;
 for(;j<7;j++){const p=ps[j],v=[];for(const a of R)for(let b=0;b<p;b++)if(ok[j][(a+W*b)%p])v.push(a+W*b);R=v;W*=p;}
 R.sort((a,b)=>a-b);
 const hits=[],primeOnly=[];let tries=0,placements=0;
 for(let b=lo-lo%W;b<=hi;b+=W)for(const a of R){
  const n=b+a;if(n<lo||n+130>hi)continue;
  tries++;let i=j;for(;i<ps.length&&ok[i][n%ps[i]];i++);if(i!==ps.length)continue;
  if(!Q.every(q=>isPrime(n+q)))continue;
  placements++;let guard=0;for(let q=2;q<130;q+=2)if(!mask.has(q)&&isPrime(n+q)){guard=q;break;}
  if(!guard)hits.push(n);else if(primeOnly.length<10)primeOnly.push([n,guard]);
 }
 return {W,wheel:R.length,hits,primeOnly,tries,placements};
}
const out=[];
for(const X of [A,refl(A),B,refl(B)]){
 const Q=X.map(x=>2*x),M=new Set(Q),t=[],u=scan(X,200,5000000000);
 for(let n=3;n<200;n+=2)if(Q.every(q=>isPrime(n+q))) {
  let ok=true;
  for(let q=2;q<130;q+=2)if(!M.has(q)&&isPrime(n+q)){ok=false;break;}
  t.push([n,ok]);
 }
 out.push([u.placements+t.length,[...t.filter(x=>x[1]).map(x=>x[0]),...u.hits]]);
}
const want=[[157,[1594307983]],[165,[]],[270,[2323424293]],[247,[38952037,1139571757,3060456877,4202280427,4991135167]]];
if(JSON.stringify(out)!==JSON.stringify(want))throw Error(JSON.stringify(out));
~~~
