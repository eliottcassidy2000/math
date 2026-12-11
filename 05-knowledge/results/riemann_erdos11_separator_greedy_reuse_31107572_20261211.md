# A separator-greedy CRT bank gives more than 31.107572% reuse

In the finite-prefix certificate model of [the 30.48%–31.44% bound](https://github.com/eliottcassidy2000/math/commit/3c3962f058d0382648dff561aaf587ab95bfbb3e), retain all lifting prime-square orders and the two specified unlifted orders 364 and 1755. The limiting optimally reusable fraction C then satisfies

    0.31107572 < C < 0.3144.

The improvement is on the lower side; the upper bound is inherited. In particular the leading coefficient 2(1−C) of K log K in the minimum log certificate modulus is less than 1.37784856. This is about the restricted construction model and does not decide [Erdős #11](https://www.erdosproblems.com/11). For the prime-square connection see [Granville–Soundararajan](https://dms.umontreal.ca/~andrew/PDF/wieferich.pdf).

## Exact conditional slices, not a product of marginal guesses

Suppose a fixed bank covers exponents in U with period L and another witness has period m. Put g=gcd(L,m). Conditional on e≡r mod m, the reduction e mod L is uniform on the single r mod g slice. Thus the best addition is exactly

    gain(U,m) = (1−min_(s mod g) Pr(U | e≡s mod g))/m.

This reduces the phase domain from m to gcd(L,m), without dropping any overlap information. If gcd=1, the gain is exactly (1−density(U))/m. Without a coprimality assumption, averaging and the trivial upper bound give (1−density(U))/m ≤ gain ≤ 1/m. In particular a hypothetical additional reusable modulus, kept separate from the prescribed bank, increases the limiting C by at least (1−C)/m and at most 1/m. To prove the lower inequality at the supremum, apply the phase average to a finite bank with density tending to C; to prove the upper inequality, delete the new row from each candidate. This does not assume that any new Wieferich prime exists.

There is no need to allocate an array of L residues. Write the union indicator as a signed sum of congruence-class indicators (merge equal classes). Adding a class updates this sum by inclusion–exclusion using generalized CRT; incompatible intersections drop out. If a term is (b mod l,c), then among candidate phases the term contributes to overlap iff r≡b mod gcd(l,m), at weight c/lcm(l,m). All comparisons can use denominator lcm(L,m). This is an exact greedy step, not a claim of joint global optimality.

## Certificate

Start with the earlier six-row core, then add the next 17 shortest noncore periods in order, breaking phase ties by smallest residue. The final triples (prime, period, chosen phase) are:

    3 6 0
    5 20 1
    7 21 1
    13 156 2
    1093 364 3
    3511 1755 5
    11 110 3
    17 136 3
    31 155 2
    23 253 0
    19 342 2
    43 602 5
    73 657 8
    29 812 7
    41 820 9
    127 889 2
    89 979 1
    47 1081 1
    37 1332 32
    151 2265 14
    71 2485 20
    53 2756 7
    79 3081 8

The merged union has 1,516 signed terms. Its exact density is n/D with

    n = 251717365526345030002198117436615
    D = 819888173519791311320796014483880.

That alone covers about 30.7014266%. The unused reusable rows through prime 10^6 have sum of widths at least S=5878086744612/10^15 (sum individual floor roundings); independently uniform phases contribute at least (1−n/D)(S−S²/2) in expectation, by the second Bonferroni inequality, since the fixed uncovered set is independent of the chosen phases. Some assignment achieves at least this mean. The bound is 0.3110757239... by exact rational comparison against 0.31107572. No tail estimate is needed for the lower bound; omitting later rows can only lower the result.

A full coordinate-ascent sweep on the listed bank, recomputing each optimum against the other 22 fixed rows, finds no increasing single-row move. Coordinated changes can still help. The short-period replay is below; the order and reuse inventory through 10^6 is the sieve in the linked prior certificate, with the final sum replaced by the listed floor sum over primes absent from this bank.

```js

function gcd(a,b){while(b){[a,b]=[b,a%b]}return a}
function mod(a,b){let x=a%b;return x<0n?x+b:x}
function inv(a,b){let u=1n,v=0n;while(b){let q=a/b;[a,b]=[b,a-q*b];[u,v]=[v,u-q*v]}return u}
function crt(a,l,b,m){const g=gcd(l,m),q=m/g;if((b-a)%g)return null;const z=q===1n?0n:mod(((b-a)/g)*inv(mod(l/g,q),q),q);return [a+l*z,l*q]}
function add(terms,b,m){
 let map=new Map(terms.map(([a,l,c])=>[a+":"+l,[a,l,c]]));
 function put(a,l,c){const key=a+":"+l,r=map.get(key);if(r){const z=r[2]+c;if(z)map.set(key,[a,l,z]);else map.delete(key);}else if(c)map.set(key,[a,l,c]);}
 put(b,m,1n);
 for(const [a,l,c] of terms){let pair=crt(a,l,b,m);if(pair)put(...pair,-c)}
 return [...map.values()];
}
function best(terms,L,m){
 let g=gcd(L,m),D=L/g*m;const a=Array(Number(g)).fill(0n);
 for(const [b,l,c] of terms){
  const w=gcd(l,m),hit=c*(D/(l/w*m));
  for(let j=Number(b%w);j<a.length;j+=Number(w))a[j]+=hit;
 }
 let i=0;for(let j=1;j<a.length;j++)if(a[j]<a[i])i=j;
 return [BigInt(i),D,a[i]];
}
function coherence(bank){let T=[],L=1n;for(const [p,m,b] of bank){T=add(T,b,m);L=L/gcd(L,m)*m;}return [T,L];}
function density(T,L){return T.reduce((n,[a,l,c])=>n+c*(L/l),0n);}

const bank=[[3,6,0],[5,20,1],[7,21,1],[13,156,2],[1093,364,3],[3511,1755,5],[11,110,3],[17,136,3],[31,155,2],[23,253,0],[19,342,2],[43,602,5],[73,657,8],[29,812,7],[41,820,9],[127,889,2],[89,979,1],[47,1081,1],[37,1332,32],[151,2265,14],[71,2485,20],[53,2756,7],[79,3081,8]].map(([p,m,r])=>[p,BigInt(m),BigInt(r)]);
const [T,D]=coherence(bank), n=density(T,D), Q=10n**15n, w=5878086744612n;
if(T.length!==1516||n!==251717365526345030002198117436615n||D!==819888173519791311320796014483880n)throw Error("bank");
const num=2n*n*Q*Q+(D-n)*(2n*w*Q-w*w), den=2n*D*Q*Q;
if(num*100000000n<=31107572n*den)throw Error("lower bound");
for(let j=0;j<bank.length;j++){
 const [,m]=bank[j],[B,L]=coherence(bank.filter((_,i)=>i!==j));
 const [r,E]=best(B,L,m),v=density(add(B,r,m),E);
 if(v*D>n*E)throw Error("improvement");
}
```
