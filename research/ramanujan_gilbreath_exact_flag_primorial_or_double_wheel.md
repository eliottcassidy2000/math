# Primorial or double for the exact height-18 terminal packet

The [height-18 reflected join to 00100](https://github.com/eliottcassidy2000/math/blob/69fc54ed04492a03155ebffdc4704b4a9e2099bf/research/gilbreath-exact-00100-cap-eighteen-prime-admissible-lift.md) adds five moving right-strip offsets to the periodic packet. The [primorial-or-double rule](https://github.com/eliottcassidy2000/abstract-structures/blob/53637cc874baf04a0e7f860528a589158740d71f/abstract-concepts/gilbreath-cap-eighteen-wheel-primorial-or-double.md) still holds for the exact terminal packet at every positive depth divisible by eight **except depth eight**.

At depth d let L=d−5 ≡3 mod 8 count the marked prime terms in the constant-gap bulk, and let P_L be the odd primorial through L. The marked terms are x+2jA+C_j, with six-entry head (0,0,4,18,34,34), bulk 70 repeated L times, and five-entry tail (102,130,150,174,190).

* For L=3, the least locally admissible A is 12=4P_L.
* For 11≤L≤67 in the allowed residue class, A=P_L works.
* For L≥75 put p=L+2. The least A is 2P_L precisely when p is prime and **4P_L≡−35,−104, or −80 mod p**. Otherwise it is P_L.

This concerns local admissibility, not fixed-translation primality or consecutivity.

## Two-ended residue test

The L-term progression forces every odd prime ≤L to divide A. The ten offsets leave a residue at all such primes: check 2,3,5,7 directly and use cardinality starting at 11. Primes above L+11 cannot obstruct. For p=L+r in the remaining interval with L≥75 we have even r∈{2,4,6,8,10}. If u=2A vanishes modulo p, the ten-offset test passes. Otherwise subtract the first bulk term and divide by u. The bulk covers 0,…,L−1. An obstruction must fill all holes L+h, 0≤h<r. A head entry j meets a hole only at u=c/(h−j+6−r) with c in (−70,−70,−66,−52,−36,−36); a right entry k only at u=c/(h−k) with c in (32,60,80,104,120). Denominator zero cannot work here. Intersect these candidate sets over the holes. Over Q the intersection is {−35/2,−52,−40} if r=2, and empty otherwise. The only primes that could change the intersections divide nonzero cross determinants between first-hole and later candidates. The replay checks this finite set in the required residue class.

In doubled coordinates the forbidden set is S={−35,−104,−80}. If both P_L and 2P_L fail, p divides 2s−s' for s,s' in S. The only possible p≥75 is 173, but its L=171 has P_L≡53 and is allowed already. The small lengths are checked directly. The finite sweep through L=10,000 finds only L=315 and 659 needing the factor two, aside from the L=3 exception.

```js
const X=[-70,-70,-66,-52,-36,-36],Y=[32,60,80,104,120],H=[0,0,4,18,34,34],T=[102,130,150,174,190];
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a),mod=(a,p)=>(a%p+p)%p;
const norm=(n,d)=>{const g=gcd(n,d);return [n*Math.sign(d)/g,Math.abs(d)/g];};
const eq=([a,b],[c,d],p)=>p?mod(a*d-b*c,p)===0:a*d===b*c;
const candidates=(r,h)=>[...X.map((c,j)=>[c,h-j+6-r]).filter(z=>z[1]),
 ...Y.map((c,j)=>[c,h-j]).filter(z=>z[1])].map(z=>norm(...z));
for(const r of [2,4,6,8,10]){
 const S=Array.from({length:r},(_,h)=>candidates(r,h)), exact=r===2?[[-35,2],[-52,1],[-40,1]]:[];
 const P=new Set();
 for(const [a,b] of S[0])for(const Z of S.slice(1))for(const [c,d] of Z){
  const n=Math.abs(a*d-b*c);if(!n)continue;
  for(let p=2;p<=n;p++)if(n%p===0&&prime(p))P.add(p);
 }
 const live=p=>S[0].filter(z=>S.every(W=>W.some(y=>eq(z,y,p))));
 const check=p=>live(p).every(z=>exact.some(y=>eq(z,y,p)))&&exact.every(z=>live(p).some(y=>eq(z,y,p)));
 if(!check(0))throw Error('rational intersection');
 for(const p of P)if(p>14&&p-r>=75&&(p-r)%8===3&&!check(p))throw Error('exception');
}
const primes=Array.from({length:10011},(_,i)=>i).filter(prime);
const coeff=(L,p)=>primes.filter(q=>q>2&&q<=L).reduce((a,q)=>a*q%p,1);
function ok(L,k){
 for(let p=L+1;p<=L+11;p++)if(prime(p)){
  const A=k*coeff(L,p)%p,S=new Set;
  for(let j=0;j<L+11;j++)S.add(mod(2*j*A+(j<6?H[j]:j<L+6?70:T[j-L-6]),p));
  if(S.size===p)return false;
 }return true;
}
if(ok(3,1)||ok(3,2)||ok(3,3)||!ok(3,4))throw Error('depth eight');
for(let L=11;L<=67;L+=8)if(!ok(L,1))throw Error('small depth');
if(!ok(171,1)||coeff(171,173)!==53)throw Error('173');
const A=[-35,-104,-80],doubles=[];
for(const x of A)for(const y of A){
 const d=Math.abs(2*x-y);
 for(let p=75;p<=d;p++)if(prime(p)&&d%p===0&&p!==173)throw Error('doubling');
}
for(let L=75;L<=10000;L+=8){
 const p=L+2,bad=prime(p)&&A.some(a=>mod(4*coeff(L,p)-a,p)===0);
 if(ok(L,1)===bad||(bad&&!ok(L,2)))throw Error('finite audit '+L);
 if(bad)doubles.push(L);
}
if(doubles.join()!=='315,659')throw Error('audit count');

```
