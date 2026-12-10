# Finite Brocard verification inherited from exhaustive prime-gap records

The [square-root gap transfer](brocard_square_root_gap_transport_20261210.md) turns a published maximum-gap computation into a finite verification of the [Brocard target](https://conjectures.io/problems/brocard-brocard-conjecture), without re-sieving the prime-square ranges.

* **Peer-reviewed computational input:** Oliveira e Silva, Herzog and Pardi's [Table 8 and §2.2](https://www.ams.org/mcom/2014-83-288/S0025-5718-2013-02787-1/S0025-5718-2013-02787-1.pdf#page=18) give maximum consecutive-prime gap 1476 for completed gaps through 4·10^18. This certifies all Brocard pairs with p≥3 and q≤2·10^9, equivalently all starts p≤1,999,999,943.
* **Community computational extension:** using the Prime Gap Searches project's [reported exhaustive coverage through 10^20](https://primegap-list-project.github.io/fully-analyzed/) and the corresponding [maximal record 1724 below that bound](https://pzktupel.de/RecordGaps/GAP01.php), the same argument certifies q≤10^10, equivalently starts p≤9,999,999,943. This extension depends on the community coverage report, not on the peer-reviewed 2014 computation.

Both use completed ambient gaps only. The replay checks explicit terminal primes within the searched ranges, above the square of the last q. Accordingly neither computation is being assumed to cover a gap crossing its upper boundary.

## Reduction

Suppose an exhaustive computation gives d≤G for all consecutive prime gaps with upper prime at most Y. If r>G², a gap starting at r and ending below Y then satisfies d<√r. For smaller starts, an ordinary integer sieve up to 3,610,000 confirms that the only gaps with d≥√r and r≤1724² are

    (3,5), (7,11), (13,17), (23,29), (31,37), (113,127).

The sieve includes a prime beyond 1724², so every relevant small-start gap is complete. Thus no long ambient gap meeting [p²,q²] exists for p≥13 and q² below the terminal certified prime. By the square-root transfer a bad interval must meet a long ambient gap, so it cannot occur. The four initial pairs p=3,5,7,11 are checked directly, with four primes in each open square interval. No assertion is made for the excluded pair (2,3).

## Exact finite replay

The large terminal primes have short recursively certified factorizations of p−1. A witness for each distinct prime divisor of p−1 has the full corresponding prime-power order modulo every prime divisor of p. Thus each prime divisor of p is at least p, as in Lucas's test. The small portions use trial division and Eratosthenes only.

```js
const endpoints=[{"Y":2000000000,"p":1999999943,"q":1999999973,"distance":"107999999271"},{"Y":10000000000,"p":9999999943,"q":9999999967,"distance":"659999998911"}];
const trees=[{"q":"3999999999999999887","d":"113","cert":[["4318891",[["2",1,2],["3",1,2],["5",1,2],["19",1,2],["7577",1,2]]],["2712263549",[["2",2,2],["157",1,2],["4318891",1,2]]],["181818181818181813",[["2",2,2],["3",1,3],["29",1,2],["192631",1,2],["2712263549",1,2]]],["3999999999999999887",[["2",1,5],["11",1,2],["181818181818181813",1,2]]]]},{"q":"99999999999999999989","d":"11","cert":[["25776253",[["2",2,2],["3",3,2],["31",1,2],["7699",1,2]]],["158059983397",[["2",2,2],["3",1,2],["7",1,2],["73",1,2],["25776253",1,2]]],["99999999999999999989",[["2",2,2],["11",1,2],["179",1,2],["80329",1,2],["158059983397",1,2]]]]}];
const assert=x=>{if(!x)throw Error("certificate");};
const smallPrime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
function gcd(a,b){while(b)[a,b]=[b,a%b];return a<0n?-a:a;}
function pow(a,n,p){let z=1n;for(;n;n>>=1n,a=a*a%p)if(n&1n)z=z*a%p;return z;}
for (let i=0;i<2;i++){
 const {p,q,Y}=endpoints[i], top=trees[i], proved=new Set();
 assert(smallPrime(p)&&smallPrime(q));
 for(let z=p+1;z<q;z++)assert(!smallPrime(z));
 for(let z=q+1;z<=Y;z++)assert(!smallPrime(z));
 for(const [P,F] of top.cert){
  const N=BigInt(P);let product=1n;const used=new Set();
  for(const [s,e,w] of F){
   const L=BigInt(s),a=BigInt(w);
   assert(!used.has(s)&&e>=1);used.add(s);
   assert(proved.has(s)||(L<1000000n&&smallPrime(Number(L))));
   product*=L**BigInt(e);
   assert(pow(a,N-1n,N)===1n&&gcd(pow(a,(N-1n)/L,N)-1n,N)===1n);
  }
  assert(product===N-1n);proved.add(P);
 }
 assert(proved.has(top.q)&&BigInt(q)**2n<BigInt(top.q)&&BigInt(top.q)<=BigInt(Y)**2n);
}
const M=3610000,S=new Uint8Array(M+1).fill(1);S[0]=S[1]=0;
for(let p=2;p*p<=M;p++)if(S[p])for(let z=p*p;z<=M;z+=p)S[z]=0;
const expected=[[3,5],[7,11],[13,17],[23,29],[31,37],[113,127]], found=[];
let a=2;
for(let b=3;b<=M;b++)if(S[b]){
 if(a<=1724**2&&(b-a)**2>=a)found.push([a,b]);
 a=b;
}
assert(a>1724**2&&JSON.stringify(found)===JSON.stringify(expected));
for(const [p,q] of [[3,5],[5,7],[7,11],[11,13]]){
 let n=0;for(let s=p*p+1;s<q*q;s++)n+=S[s];assert(n>=4);
}
console.log("local and terminal certificates passed");
```

This is a verification through an explicit finite cutoff using cited computations and a small independent replay, not a proof of Brocard beyond those cutoffs. In the [seminar's sparse-grid discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796892176662659), reducing the number of readouts did not by itself supply the needed arithmetic estimate. Here the analogous role of the trusted input is explicit: the square-root transfer cuts down what needs to be replayed but does not replace the exhaustive max-gap bound.
