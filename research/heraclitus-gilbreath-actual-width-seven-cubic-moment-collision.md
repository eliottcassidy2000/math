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
