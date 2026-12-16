# Sharp erasure resilience for disjoint adjacent Newton swaps

A swap from slot x to x+1 contributes W^x(W−1). After dividing by W−1, its truncated moment column is E_r(x)=(binom(x,k)) for 0≤k<r. A bank of swaps is t-erasure-resilient here if **every** deletion of at most t swaps still leaves columns spanning ℤ^r. The swaps must have disjoint pairs of physical slots. We count formal integer generation, not the ability to realize arbitrary integer coefficients by one-use toggles.

**For r≥2 a power of two and t≥1, the exact minimum number of swaps is r(t+1). For odd t the exact minimum physical span is 2r(t+1)** (span is last slot minus first). In particular a quartic bank surviving any one missing swap needs **eight disjoint swaps, spanning at least 16**, and both bounds hold simultaneously. This upgrades the [one-swap quartic generator](https://github.com/eliottcassidy2000/math/blob/0be7028d8a5c23ec128ba55ed7356f61ec386371/research/gilbreath-four-center-quartic-smith-named-cleanup.md) to a full bank that does not rely on the original coarse centers.

For r=1 every column equals 1, so t+1 adjacent pairs suffice and the minimum physical span is 2t+1.

## Exact count

For r=2^m, reduction of E_r(x) modulo 2 depends only on x mod r, by the binary binomial formula. The r resulting columns are independent (the matrix at 0,…,r−1 is triangular). Thus each residue must have at least t+1 swaps, since otherwise erasing the entire residue leaves a mod-two rank defect. This argument also gives a lower bound 2^floor(log₂r)(t+1) for non-dyadic dimensions by discarding rows.

For an upper bound on cardinality at all t≥1, use r(t+1) sites in r groups of t+1. At each prime p≤r(t+1), give the groups residues 0,…,r−1 modulo a power of p larger than r. These residues again give the triangular chart modulo p and at least one copy survives every t erasures. As in the [wide-center index-one construction](https://github.com/eliottcassidy2000/math/blob/0fe12888bb4f39a8ddd1504cced9eee535e16cfc/research/gilbreath-newton-r-plus-one-wide-centers-index-one.md), choose the addresses successively by CRT. For each larger prime already dividing a difference between two previously selected addresses, impose on the new address any residue avoiding all previous addresses. There is one available because the prime exceeds the entire number of sites. Every such prime then has at most one colliding pair in the finished bank. After t erasures at least r(t+1)−t−1≥r distinct residues remain when r≥2, and p>r makes the Newton columns row-equivalent to powers. Choose each address arbitrarily far out in its permitted progression, so supports never overlap. Full rank at every prime means the integer span has index one.

## Sharp compact bank when t is odd

Put n=r(t+1) and take left addresses
```
0, 2, …, n−2 ; n+1, n+3, …, 2n−1 .
```
The physical slots run from 0 through 2n. Modulo 2, the even and odd rails contain exactly t+1 copies of each class of their parity modulo r, because each rail has n/2 sites. For any odd prime, split each rail into consecutive blocks of r addresses of step two. There are t+1 blocks, because t+1 is even. At least one entire block survives any t erasures, and its Newton determinant is 2^(r(r−1)/2), a unit at every odd prime.

A span below 2n cannot work: disjoint pairs already need 2n slots, and at span 2n−1 they tile an interval with all left endpoints of the same parity. At span 2n there is exactly one unused slot. It must be internal, and to get enough representatives of both parities it must split the two rails into n/2 swaps each. Thus for odd t the minimal-span bank is unique up to translation. For even t the count remains sharp by CRT; compactness at the same span is not claimed.

For r=4 and t=1 the left addresses are (0,2,4,6,9,11,13,15). Without erasures a five-swap bank (0,2,4,7,13) already has full span. Both statements concern abstract routing; a particular board may not offer the required signs.

```js
function gcd(a,b){return b?gcd(b,a%b):(a<0n?-a:a);}
function index(A,r){
 let H=1n,f=1n;for(let i=1;i<r;i++){f*=BigInt(i);H*=f;}
 let g=0n;
 function go(xs,i,p){if(xs.length===r){g=gcd(g,p/H);return g===1n;}
  for(let j=i;j<=A.length-r+xs.length;j++){let q=p;for(const x of xs)q*=BigInt(A[j]-x);xs.push(A[j]);if(go(xs,j+1,q))return true;xs.pop();}
  return false;
 }
 go([],0,1n);return g;
}
function surviving(A,r,t){
 let tested=0;
 function drop(i,R){
  if(R.length===t){tested++;const S=A.filter((_,j)=>!R.includes(j));if(index(S,r)!==1n)throw Error("erasure "+R);return;}
  for(let j=i;j<=A.length-t+R.length;j++){R.push(j);drop(j+1,R);R.pop();}
 }
 drop(0,[]);return tested;
}
for(const [r,t,want] of [[2,1,4],[4,1,8],[4,3,560],[8,1,16]]){
 const n=r*(t+1),A=Array.from({length:n},(_,j)=>2*j+(j>=n/2?1:0));
 if(surviving(A,r,t)!==want)throw Error("count");
}
if(index([0,2,4,7,13],4)!==1n||surviving([0,2,4,6,9,11,13,15],4,1)!==8)throw Error("quartic examples");
console.log("verified");
```
