# Two disjoint Gilbreath grafts that obey a genuine local log-squared gap cap

Extends the [actual global-cap disjoint-graft theorem](https://github.com/eliottcassidy2000/math/blob/a6bf4e574610d782b6ce7dfd917e3336b13f1013/research/hardy-gilbreath-exact-cap-disjoint-graft-named-read-lower-bound.md). We give two disjoint finite countermodels for the *local* Cramer-size cap with coefficient ONE, retaining the exact actual exterior, all indexed mod-4 labels, and the wheel through 3. These are fake tapes, not failures of Gilbreath on consecutive primes. The growing-wheel asymptotic local-cap problem remains open.

Use the actual first 1,048,576 half-gaps from p_0=3, endpoint 16,290,089, observed full maximal gap H=154 (as certified in the cited proof). Require every gap from a left endpoint x>=11 to satisfy

    next-x <= (log x)^2

and also the exact global cap 154. The initial small-prime exceptions are fixed true data. The whole actual tape obeys this local limit on the stated domain: verify the first 25,992 gaps from left endpoint 11 through the last prime below 300,000, and after that use H=154 < log²(299993). The verification uses rational lower bounds, not floating-point decisions.

The following two tapes replace only the open interiors of the indicated actual rank intervals:

1. (7,10), actual endpoints 23,37: new list after 23 is **25,35,37**. The two successive gaps 2,10 are changed before restoration; the half-gap apex at rank 9 is 2, and the full prime-2 difference wall first fails at depth 10 (leading value 3).
2. (12,29), actual endpoints 43,127: new list after 43 is **55,61,67,73,79,83,85,91,95,97,101,109,115,119,121,125,127**. The first changed gap already has half-gap apex 2; the full wall first fails at depth 14 (leading value 3).

In both, every new number is odd, survives the wheel through 3, and equals the actual prime in that rank modulo 4. The true endpoint is restored exactly. Every modified gap satisfies the local limit with coefficient one. The worst changed-gap ratios are 10/log²(25) and 12/log²(43) respectively. Both are below one; all other modified gaps are smaller. The global maximum survives unchanged because the edited gaps and removed original gaps lie in these tiny initial windows. The constructed failure is irreversible under extension since its dependency prefix is complete.

Their open rank intervals and numerical label ranges are disjoint. Consequently on the actual-answer transcript a named individual rank probe or a single composite exclusion can eliminate at most one of these two tapes. At least TWO extra such tests are necessary even with the local cap at every tested starting point and the exact observed global cap. This is a finite-data lower bound for the wheel-3/mod-4 relaxation only.

## What one-step versus multistep control changes

The exact inverse right-diagonal scan under the global cap has 133 nonempty feeds through rank 4096, last at rank 152, as before. Retaining the correct mod-4 label, wheel through 3, and the LOCAL cap leaves just one eligible single-feed witness: rank 12, 43->55. There are 1,572 named wheel-compatible feeds before applying the local cap, none ambiguous under rational log bounds. Upgrading the wheel to 5 or the named modulus to 6 or 12 eliminates even this sole one-step choice. In contrast the first displayed two-step graft does not require an immediately unsafe feed: it buys a later failure through the actual changing diagonal.

A separate bounded search (at most three modified steps before the failure, frozen true prefix j<=200, restoration within 120 further ranks) found exactly the two returned starting ranks for wheel3/mod4. No restoring witness in this search was found for wheel3/mod6, wheel3/mod12, wheel5/mod4, wheel5/mod6, wheel7/mod4, wheel11/mod4 or wheel17/mod4. This is not a proof of safety under arbitrary multi-step modifications. The local-cap threshold test in the search is exact for every odd starting point up to 5000: lower and upper log approximations yield identical floors. The all-input inverse scan avoids scanning the full fold at every gap by maintaining a bit mask and its reversed mask. If z encodes a subset of [0,C], R its C-centered reversal, the inverse under x->|x-d| has masks
    z' = ((z << d) | (R >> (C-d))) & mask
    R' = ((R >> d) | (z << (C-d))) & mask.
A full proof of emptiness after longer arbitrary prefixes requires a new reachability invariant, not this finite search.

## Exact arithmetic replay of the two witnesses

The following JavaScript verifies the log cap on both literal grafts and on actual primes up to the global-cap handoff. It uses the positive series log((1+v)/(1-v))=2 sum v^(2j+1)/(2j+1), 0<=v<=1/3. Keeping eight terms and rounding each summand DOWN at scale 10^9 is a strict rational lower bound; adding 12 units per logarithm summation gives an upper bound because the geometric tail is <2 units and eight floors cost <8. No floating-point logarithm is required by the cap verification.

```js
const Q=1000000000n;
function al(a,b){let out=0n,aa=a,bb=b;for(let j=0;j<8;j++){
 out+=2n*Q*aa/(BigInt(2*j+1)*bb);aa*=a*a;bb*=b*b;
}return out}
const ln2=al(1n,3n);
function ll(x){let k=31-Math.clz32(x),a=BigInt(x),b=1n<<BigInt(k);
 return BigInt(k)*ln2+al(a-b,a+b);
}
let F=new Uint8Array(300001),p=[];
for(let i=2;i*i<F.length;i++)if(!F[i])for(let j=i*i;j<F.length;j+=i)F[j]=1;
for(let i=3;i<F.length;i+=2)if(!F[i])p.push(i);
const ck=(a,b)=>{let g=BigInt(b-a),L=ll(a);if(g<=0n||g*Q*Q>L*L)throw Error([a,b]);};
for(let i=4;i<p.length;i++)ck(p[i-1],p[i]);
if(ll(p.at(-1))**2n<=154n*Q**2n)throw Error("global handoff");
const G=[[7,10,[25,35,37],10],[12,29,[55,61,67,73,79,83,85,91,95,97,101,109,115,119,121,125,127],14]];
for(let [j,k,w,first] of G){
 if(w.length!==k-j||w.at(-1)!==p[k])throw Error("anchor");
 let prev=p[j];
 for(let i=0;i<w.length;i++){
  let x=w[i];ck(prev,x);
  if(x-prev>154||x%3===0||x%4!==p[j+1+i]%4)throw Error("named");
  prev=x;
 }
 let a=[2,...p.slice(0,j+1),...w],r=0,fail=0;
 while(a.length>1){
  a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));r++;
  if(!fail&&a[0]!==1)fail=r;
 }
 if(fail!==first)throw Error("first wall");
}
console.log("local-cap grafts verified",p.length-4);
```

## Three archived structure routes

* [Nonoverlap staircase and odd-phase colors](https://github.com/eliottcassidy2000/math/blob/dc333287246e87788d9ba6fe89233bdee17172d0/research/hardy_gilbreath_nonoverlap_marked_odd_colors_20261213.md) says the actual dependency footprint is the right geometric mark; the two counterfeit footprints have disjoint changed numerical and rank interiors.
* [Opposite staircase odd strand survival](https://github.com/eliottcassidy2000/math/blob/42bc26d62b1508e5b90c7a9a1b6106b70c8849bf/research/hardy_gilbreath_odd_staircase_strands_20261213.md) retains the separate magnitude mark. The two-step graft is the converse warning: locally modest gaps and every mod-4 label do not certify the initial survival.
* [Modular Collatz eighth wedge and cubic coordinate](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/micro_macro_descent_atlas_20261205/THE-EIGHTH-WEDGE-AND-THE-CUBIC-COLLATZ-COORDINATE.md) retains both product magnitude and the signed representative. Here magnitude is constrained at its actual left address rather than terminal height. It is already insufficient in the weakest wheel chart.

This local-cap obstruction does not certify a growing number of disjoint countermodels with larger prime wheels. The next question is whether the three-step exclusion at wheel5 is a short finite phenomenon or follows from an invariant that survives arbitrarily long synthetic extensions.
