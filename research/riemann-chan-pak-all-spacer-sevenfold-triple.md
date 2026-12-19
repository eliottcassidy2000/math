# An all-spacer sevenfold triple

The [earlier 49-fold ray](https://github.com/eliottcassidy2000/math/blob/71c423fe87845c82088b9afe4d91a9acb9d95722/research/chan-pak-common-tail-spliced-sevenfold-rays-all-odd-classes.md#a-49-fold-ray-and-an-exact-triple-rooted-at-853) supplied its middle value only at one spacer length. There is an all-length middle: put P(r)=161525·2^r+263. The following three fixed-spacer words give **exactly P(r), 7P(r), and 49P(r)** for every r≥1.

| Factor | Before the zero spacer | After the spacer | (slope, intercept) |
|---:|---|---|---|
| 1 | 101000101 | 111100000 | (161525,263) |
| 7 | 101000101 | 100101100100 | (1130675,1841) |
| 49 | 101100011 | 100101110001010 | (7914725,12887) |

All three tournaments are strong, since the words start at 1 and end at 0. The base count at r=8 is the prime **41,350,663** (verified by integer trial division up to its square root). This exhibits a prime-rooted triple but says nothing about infinitely many primes.

The calculation uses the [two-coefficient splice dictionary](https://github.com/eliottcassidy2000/math/blob/0860be964a45565de0c82d7b657d25e1add11796/research/riemann-chan-pak-sevenfold-splice-exact-first-prime-lanes.md): split slope S as U·A with U the prefix's ordinary binary value, A−1 the suffix's reversed-complement value. The intercept is H(prefix)+H(suffix)−U. It is vital to match both coefficients. The first two levels here even share their literal prefix: U=325; only the third changes it to U=355.

The smallest base count of this form, with r≥1 and unrestricted normalized fixed words, is **323313**, attained in this ray at r=1. Indeed H≥S+2, so all competitors are contained in the finite domain of odd S≤323311. The replay enumerates divisor pairs for S first, then tests their intercepts at 7S and 49S. It permits all endpoint lengths and finds only (S,B)=(161525,263) in that domain. This does not challenge 853 as a smaller isolated triple.

```js
const N=323311,M=7*N, sp=new Int32Array(M+1);
for(let p=3;p*p<=M;p+=2)if(!sp[p])
  for(let z=p*p;z<=M;z+=2*p)if(!sp[z])sp[z]=p;
function divs(n){
  let a=[1];
  while(n>1){
    let p=sp[n]||n,m=a.length,q=1;
    do{q*=p;n/=p;for(let j=0;j<m;j++)a.push(q*a[j]);}while(n%p===0);
  }
  return a;
}
const suffix=A=>((A-1).toString(2)==="0"?"":(A-1).toString(2))
    .split("").reverse().map(b=>b==="0"?"1":"0").join("");
function H(w){
  let p=0,h=1,last=0;
  for(const ch of w){const b=+ch;if(!b)h+=p+last;p=2*p+b;last=b;}
  return h;
}
const hp=new Map(),hs=new Map();
function B(S,U){
  const A=S/U;
  if(!hp.has(U))hp.set(U,H(U.toString(2)));
  if(!hs.has(A))hs.set(A,H(suffix(A)));
  return hp.get(U)+hs.get(A)-U;
}
const triples=[];
for(let S=1;S<=N;S+=2){
  const wanted=new Set(divs(S).map(u=>7*B(S,u)));
  const d7=divs(7*S);
  const mids=d7.map(U=>B(7*S,U)).filter(x=>wanted.has(x));
  if(!mids.length)continue;
  let base=S,P=49;while(base%7===0){base/=7;P*=7;}
  // Divisors of 49S: already-known divisors of 7S and one new top 7-exponent.
  const d49=d7.concat(divs(base).map(u=>u*P));
  const high=new Set(d49.map(U=>B(49*S,U)));
  for(const b of new Set(mids))if(high.has(7*b))triples.push([S,b/7]);
}
if(JSON.stringify(triples)!=="[[161525,263]]")throw Error(triples);
const check=41350663;
for(let d=2;d*d<=check;d++)if(check%d===0)throw Error(d);
```
