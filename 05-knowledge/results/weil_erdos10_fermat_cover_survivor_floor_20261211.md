# Erdős #10: a sharp survivor floor for Fermat-prime-only covers

[Problem statement at Conjectures.io](https://conjectures.io/problems/erdos10-erdos-10) · [Erdős Problems registry](https://www.erdosproblems.com/10).

A covering-congruence approach tries to make every candidate residual `n-S` divisible by a selected prime, where `S` is a sum of at most two powers of 2. The five known Fermat primes alone leave **at least 64** surviving exponent menus in every target class. Adding both factors of the next Fermat number still leaves **at least 126**: the fundamental exponent period grows from 32 to 64. These are sharp *counts per period*, not proportions. For exactly two summands the sharp counts are 32 and 63. None of these bounds says a surviving residual is prime.

## A general dyadic-order statement

Take a finite collection of distinct odd primes with orders of 2 in `{2,4,...,2^m}`, and at least one prime of each order. Let `T_j=2^(j+1)` for `0<=j<m`, `L=2^m`, and `c_j` be the count of primes of order `T_j`. Write `E=sum_j (c_j-1)/T_j`. Assume `L>=32` and `E<=1/4`. Independently prescribe the target residue at each prime (equivalently fix one CRT target). Count unordered exponent pairs from `Z/L`, with repeats allowed, and count singleton exponents and the empty menu separately. A menu survives if no selected prime divides the target minus its sum.

The minimum number of surviving pair menus is `L(1-E)`. The minimum for the combined empty/singleton/pair menu is `2L(1-E)`. Every minimizer has a zero target at some prime at **each** order level. Among those targets, equality holds exactly when the nonzero prime-residue filters cover a disjoint family of exponent classes of total size `LE`. More explicitly, there must be precisely one zero target at each level; each remaining target must be a power of 2 at its prime; the corresponding forbidden singleton classes must be pairwise disjoint.

## Proof

A nonzero target on a prime of order `T_j` forbids at most `L/T_j` singleton phases. The same is true for the diagonal pair `{a,a}`, whose sum is `2^(a+1)`. Their forbidden sets are translates of each other on the exponent cycle. A zero target forbids none of these menus.

First suppose each order has a zero target. An off-diagonal pair has a gap `d=b-a (mod L)` with `v2(d)=j<m`. At any prime of order `T_j`, `2^d=-1`; hence the pair is forbidden by the zero target at that level. The empty menu is also forbidden. The remaining nonzero targets have total singleton capacity at most `LE`, giving both bounds. To attain them, choose exactly one zero prime at each level and assign the remaining primes disjoint exponent cylinders of the required sizes. Pack the cylinders into the binary residue tree, largest first: already occupied larger cylinders are unions of the smaller slots, and the total capacity is at most `L`. If the chosen cylinder is `a=r mod T_j`, set that prime's target to `2^r`. Each cylinder is then filled exactly, and the diagonal cylinders translate together. This proves the claimed equality criterion within this case.

Now let `i` be the *first* level without any zero target. All primes with nonzero targets have aggregate weight at most `W=E+sum_{j>=i}1/T_j=E+2^(-i)-1/L`. Thus the losses in each of the singleton and diagonal families are at most `LW`. Consider only off-diagonal pairs with `v2(d)=i`. There are `L^2/2^(i+2)` of them. The corresponding sum is zero at **every** prime of level `i`, so these primes forbid none. At any other level, the sum for a fixed ordered gap `d` is `2^a(1+2^d)` with the second factor nonzero. A nonzero prime target forbids at most the fraction `1/T_j` of the initial phases `a`; a zero target forbids none. Below level `i`, only the excess primes can be nonzero. Above level `i`, charge all primes. The loss fraction is therefore at most `E+sum_{j>i}1/T_j=E+2^(-i-1)-1/L`, also after dividing ordered counts by two. This one off-diagonal family supplies at least
```
(L^2/2^(i+2)) (1 - E - 2^(-i-1) + 1/L)
 >= (L/2^i) (L*(1/2-E)+1)/4
 > 2L/2^i.
```
It more than compensates the extra loss `2L(2^(-i)-1/L)` across *both* singleton and diagonal families compared with `2L(1-E)). It also more than compensates the extra loss in the diagonal family alone. Hence no missing-zero target can attain either minimum.

## Consequences and limits

For a prime divisor of `F_j=2^(2^j)+1`, the order is exactly `2^(j+1)` since `2^(2^j)=-1` and the order divides a power of two. On `3,5,17,257,65537`, `(L,E)=(32,0)`; the all-zero target attains the bounds. On adjoining `641,6700417`, the exact factors of `F_5`, `(L,E)=(64,1/64)`; take all targets zero except at one of the two order-64 primes, where the target is 1. This is about these selected primes, not a claim that the five known Fermat primes are the only ones.

All menus can use positive exponents. A repeated phase can use two exponents separated by `L`; indeed distinct phase menus can be lifted using distinct binary bits, avoiding carry ambiguity. For sufficiently large targets one can choose residuals positive and larger than all selected primes. The theorem therefore blocks a universal certificate **using only the selected primes**. Other primes can cover survivors, and the open conjecture asks for actual prime residuals with a fixed number of terms. A useful next finite test is to price the non-dyadic primes needed to cover the survivor families of near-minimizing targets, not just the all-zero target.

## Archive draws

* [Joint prime minima on the divisor lattice](https://github.com/eliottcassidy2000/math/commit/8b1134dae8fde29b768b26aacade7e8a7f50cf72): stratify phase gaps by their first active order before combining local filters.
* [Conditioned sieve holes for Erdős #32](https://github.com/eliottcassidy2000/math/commit/abc82a27a97022a058e5baf083f2d00b9eaf36a0): quantify survivor families without inferring primality.
* [Digit-memory barrier for Erdős #28](https://github.com/eliottcassidy2000/math/commit/633b091c6f234693a43ba31bcd0ba519987af162): separate finite exponent-state information from actual representations.

## Exact replay

The five-prime census collapses residue targets with identical masks, and normalizes the nonzero mod-3 target by simultaneous phase translation. Each of the 16,660 lower prefixes is compared against every distinct final-prime mask, for each of the pair-only and mixed menus. The seven-prime proof is analytic; the replay also verifies the exact factors, sharpness witnesses and 768 additional seven-prime addresses.

```js
function study(K,exact = false) {
const P=[3,5,17,257,65537], H=P.map((_,i)=>1<<(i+1));
const words=[];
if(!exact) words.push([]);
if(!exact||K===1)for(let a=0;a<32;a++)words.push([a]);
if(K===2)for(let a=0;a<32;a++)for(let b=a;b<32;b++)words.push([a,b]);
const powers=P.map((p,i)=>Array.from({length:32},(_,a)=>2**(a%H[i])%p));
const masks=P.map((p,i)=>{
const q=new Map();
for(let j=0;j<words.length;j++){const r=words[j].reduce((s,a)=>s+powers[i][a],0)%p;q.set(r,(q.get(r)||0n)|(1n<<BigInt(j)));}
if(q.size<p){let r=0;while(q.has(r))r++;q.set(r,0n);}
return q;
});
const full=(1n<<BigInt(words.length))-1n;const blocks=masks[4];const read=Array.from(blocks,([r,m])=>[r,words.map((_,i)=>1n<<BigInt(i)).filter(b=>m&b)]);
let best=Infinity,witness,optimal=0,branches=0;
function dfs(i,s,address){
 if(i===4){branches++;const survivors=s.toString(2).replaceAll("0","").length;let max=-1,last;
 for(const [r,bits] of read){let hit=0;for(const b of bits)if(s&b)hit++;if(hit>max){max=hit;last=r;}}
 const v=survivors-max;
 if(v<best){best=v;witness=[...address,last];optimal=0;}
 if(v===best)optimal++;
 return;
 }
 for(const [r,m] of masks[i]){
 if(i===0&&r===2)continue;
 dfs(i+1,s&~m,[...address,r]);
 }
}
dfs(0,full,[]);
return {K,exact,words:words.length,masks:masks.map(x=>x.size),best,witness,optimal,branches};
}
const P5=[3,5,17,257,65537], P6=[...P5,641,6700417];
function assert(t){if(!t)throw Error("replay failed");}
function prime(p){for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>1;}
for (const [i,p] of P6.entries()){assert(prime(p));const T=2**(1+Math.min(i,5));assert((1n<<BigInt(T/2))%BigInt(p)===BigInt(p-1));}
assert(641*6700417===2**32+1);
function check(P,r,L){
  const h=P.map((p,i)=>Array.from({length:L},(_,a)=>Number((1n<<BigInt(a))%BigInt(p))));
  let one=0,two=0;
  for(let a=0;a<L;a++){
    if(P.every((_,j)=>h[j][a]!==r[j]))one++;
    for(let b=a;b<L;b++)if(P.every((p,j)=>(h[j][a]+h[j][b])%p!==r[j]))two++;
  }
  return [one,two];
}
const census=[study(2,true),study(2)];
assert(census[0].best===32&&census[1].best===64);
assert(census.every(x=>x.optimal===1&&x.witness.every(r=>r===0)));
assert(String(check(P6,[0,0,0,0,0,0,1],64))==="63,63");
assert(String(check(P6,[0,0,0,0,0,0,0],64))==="64,64");
let seed=20261211;
function rand(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n;}
let checked=0;
for(let t=0;t<768;t++){
  const r=P6.map((p,i)=>rand(3)===0?(1+rand(p-1)):0);
  const [s,d]=check(P6,r,64);
  const missing=r.slice(0,5).some(Boolean)||(r[5]!==0&&r[6]!==0);
  assert(d>=63 && s+d>=126 && (!missing||(d>63&&s+d>126)));
  checked++;
}
({census,checked});
```
