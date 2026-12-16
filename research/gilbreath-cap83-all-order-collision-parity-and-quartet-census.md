# Named CRT interactions: the local collision parity law and the full quartet census

Extend [Heraclitus's pair and triple census](https://github.com/eliottcassidy2000/math/blob/8bffc9db29804fdfa8b88714e276d6af3a5db855/research/heraclitus_gilbreath_cap83_permanent_pair_and_triple_correlations.md) to every order locally and to all quartets of the actual 39-site [cap-83 row](https://github.com/eliottcassidy2000/math/blob/fb19bc929a48669b641ede4a73b6d555da2060a8/research/gilbreath-shift-thirty-weighted-cap83-and-exact-tail-thinning.md). These are joint survivals of named sites in the conditioned finite CRT model, not cumulants or primality probabilities.

## An exact local rule in all orders

Let s(U) be joint survival of U. Define the pure interaction of a k-set S by the multiplicative Boolean derivative
```
I(S) = product over U⊆S of s(U)^((-1)^(k-|U|)).
```
CRT multiplies these interactions across primes. At one prime let a be the number of allowed residue classes. Assume there are fewer than a legal buckets represented by S, so all the needed joint survivals are nonzero. If S has a protected site, toggling that site's inclusion pairs terms with opposite exponents, making the interaction 1. Otherwise partition S into its r occupied legal buckets. In a bucket of size e, the sum of signs over its nonempty subsets is (-1)^(e-1), while the empty choice contributes (-1)^e. Taking the product over buckets gives
```
H_r(a) = product_(j=0)^r (1-j/a)^((-1)^(r-j) binom(r,j)),
I_local(S) = H_r(a)^((-1)^(k-r)).
```
The logarithm of H_r is the r-fold forward difference of log(1-t/a) at zero. Integrating its rth derivative on the unit r-cube gives a negative value whose magnitude lies between (r-1)!/a^r and (r-1)!/(a-r)^r. Thus a prime raises the pure interaction precisely when the number of bucket mergers k-r is odd. One collided pair raises the quartet interaction; two collided pairs lower it. A clean prime multiplies every k-set by the same H_k, whatever the active prefix did. In particular every named ratio keeps its rank, and signs cross one only downward on clean continuations.

For k≥2 and a=q-11, the damping from any selected clean primes q>M with M>11+k is bounded below by
```
1 - (k-2)!/(M-11-k)^(k-1).
```
Indeed sum the absolute log bound over *all integers* q>M and bound by the integral from M. Then use exp(-x)≥1-x. A positive lower interval certificate is therefore enough for every finite subset of later primes, not just the initial segments.

## Exact order-four census on the named lead row

At cap 2011, of the 82,251 quartets, exactly **21,063 are above one**, 61,188 below, and none tied. Every one of those signs is permanent under any finite extension by later primes. The all-integer tail bound certifies 21,062 of the positive quartets immediately. The remaining quartet of half-offsets **(2,132,159,303)** is certified by processing primes in order up to 2819 and rounding the product down at each multiplication. Positive signs surviving the most damped all-prime extension also survive any extension skipping primes.

There are 62 quartets for which at least one prime presents two legal pairs. All 62 are below one, even though 19 of them also receive a positive one-pair contribution at another prime. The local parity law explains why one must retain the actual partition rather than treating two pair collisions as two independent credits.

### Exact replay (JavaScript)
```js
const E=[0,30,62,99,137,167,215,245,275,305,335], T=69797929287393764063439298823113n;
const M=100000,P=[];for(let q=3;q<=M;q+=2)if(P.every(p=>p*p>q||q%p))P.push(q);
const R=Array.from({length:334},(_,i)=>i+1).filter(x=>!E.includes(x)&&P.filter(q=>q<=83).every(q=>(T+2n*BigInt(x))%BigInt(q)!==0n));
function run(k){
const C=[0,1,2,3,4,5].map(r=>[0,1,2,3,4,5].map(l=>{let z=1;for(let j=1;j<=l;j++)z=z*(r+1-j)/j;return l>r?0:z;}));
const factor=(a,r)=>{let u=1n,v=1n;for(let l=0;l<=r;l++){let f=(a-BigInt(l))**BigInt(C[r][l]);if((r-l)%2)v*=f;else u*=f;}return [u,v];}
let A=[],F=[1n,1n];for(const q of P.filter(q=>q>83&&q<=2011)){const e=new Set(E.map(x=>x%q)), b=R.map(x=>e.has(x%q)?-1:x%q), a=BigInt(q-e.size), fs=Array.from({length:k+1},(_,r)=>r?factor(a,r):[1n,1n]);if(b.includes(-1)||new Set(b).size<b.length)A.push([b,fs]);else{F[0]*=fs[k][0];F[1]*=fs[k][1];}}
let fact=1n;for(let j=2;j<=k-2;j++)fact*=BigInt(j);
const D=BigInt(2011-11-k)**BigInt(k-1), positives=[],suspects=[],profiles={};let npos=0,permanent=0,eq=0,zero=0, posNoCollision=0;
const W=[];function dfs(i){if(W.length===k){let u=F[0],v=F[1],pos=0,negRep=0;
 for(const [b,fs] of A){let mask=0n,s=0,ok=true;for(const j of W){if(b[j]<0){ok=false;break;}const bit=1n<<BigInt(b[j]);if(!(mask&bit)){s++;mask|=bit;}}if(!ok)continue;
 const [n,d]=fs[s];if((k-s)%2){u*=d;v*=n;pos++;}else{u*=n;v*=d;if(s<k)negRep++;}}
 const mark=String(pos)+","+String(negRep);let p=profiles[mark]??[0,0];p[0]++;profiles[mark]=p;
 if(u>v){npos++;p[1]++;if(!pos)posNoCollision++;if(u*(D-fact)>v*D)permanent++;else suspects.push({w:W.map(i=>R[i]),u,v});}
 else if(u===v)eq++;
 return;}
 for(let j=i;j<=R.length-(k-W.length);j++){W.push(j);dfs(j+1);W.pop();}
}
dfs(0);return {k,size:R.length,npos,permanent,eq,suspects,profiles,posNoCollision};
}
const k=4,X=run(k);for(const {w,u,v} of X.suspects){const H=10n**40n;let L=H,U=H, crossing=null,secured=null;function f(a){return [(a-4n)*(a-2n)**6n*a,(a-3n)**4n*(a-1n)**4n];}for(const q of P.filter(q=>q>2011)){let [n,d]=f(BigInt(q-11));L=L*n/d;U=(U*n+d-1n)/d;if(u*U<v*H){crossing=q;break;}let B=BigInt(q-15)**3n;if(u*L*(B-2n)>v*H*B){secured=q;break;}}if(crossing!==null || secured!==2819) throw Error('late certificate'); console.log({w,crossing,secured});}if(X.npos!==21063 || X.permanent!==21062 || X.eq!==0 || JSON.stringify(X.suspects.map(z=>z.w))!=='[[2,132,159,303]]') throw Error('census'); console.log({...X,suspects:X.suspects.map(z=>z.w)});
```

No assertion about actual consecutive primes follows from the finite CRT law.

## Fifth order: 575,757 named sets

At cap 2011, exactly 175,094 of the 575,757 five-site pure interactions are above one, 400,663 below, and none equal. Every sign is permanent. The elementary tail bound certifies 175,092 positive cases at once. The only two needing more are (68,69,132,218,228) and (69,119,132,218,228), sharing a four-site core. Both are certified after only extending the finite product to 2027. Again no set with a negative multiple-merger contribution can be positive on this particular row: the census has exactly 2,026 sets with such a contribution, and all are negative (rows whose second profile coordinate is nonzero, including one with two such contributions).

In the fourth-order replay above, replace the last line beginning with `const k=4,X` by the following last line. The rest of the code is unchanged. No floating-point sign test is used.

```js
const k=5,X=run(k);for(const {w,u,v} of X.suspects){const H=10n**40n;let L=H,U=H, crossing=null,secured=null;function f(a){return [(a-5n)*(a-3n)**10n*(a-1n)**5n,(a-4n)**5n*(a-2n)**10n*a];}for(const q of P.filter(q=>q>2011)){let [n,d]=f(BigInt(q-11));L=L*n/d;U=(U*n+d-1n)/d;if(u*U<v*H){crossing=q;break;}let B=BigInt(q-16)**4n;if(u*L*(B-6n)>v*H*B){secured=q;break;}}if(crossing!==null || secured!==2027) throw Error('late certificate'); console.log({w,crossing,secured});}if(X.npos!==175094 || X.permanent!==175092 || X.eq!==0 || JSON.stringify(X.suspects.map(z=>z.w))!=='[[68,69,132,218,228],[69,119,132,218,228]]') throw Error('fifth-order census');
```
