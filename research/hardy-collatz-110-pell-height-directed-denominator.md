# The 110-halving marked source needs at least 4,322,099 digits

Replaying [Riemann's four norm searches](https://github.com/eliottcassidy2000/math/blob/53820f95762b005ce80accd563bd5afdf7125e22/research/riemann-collatz-square-mark-110-certified-integer-height-floor.md) through the same 2^22 convergents per root gives a sharper bound without extending the continued-fraction scan. Instead of the universal Fibonacci growth floor, keep a directed lower bound on the **actual** denominators. The least resulting bit exponent across the four roots is 7,178,851, and any original Collatz source with the required marks satisfies
```
x > 2^14357700 > 10^4322098.
```
Thus it requires at least 4,322,099 decimal digits. No all-height obstruction or existence is claimed.

## A bounded-size one-sided denominator register

At step i the exact denominators satisfy q_i=a_i q_(i−1)+q_(i−2), initialized by q_(-1)=0 and q_(-2)=1. After the first step both are nonnegative and every later a_i is positive. Maintain integers x,y,B with q_i≥2^B x and q_(i−1)≥2^B y. The exact recurrence on the mantissas preserves this invariant. Periodically floor both mantissas after shifting them right by b bits, and increment B by b. The floor is downward, so it again preserves both bounds. Every 64 steps the larger mantissa is brought to at most 64 bits. This is an exact lower certificate, not a floating log-accumulation estimate.

At the end the four certified binary lower exponents B+floor(log2 x) are 7,179,737; 7,181,628; 7,180,910; and 7,178,851. Continued-fraction denominators are nondecreasing, so the smallest certificate is valid for every unscanned candidate. The equation and its four root receipts are as in the source above; the norm test itself is identical. If Y is an unscanned candidate denominator then x_original=(16Y²−9)/63>Y²/4, giving the displayed source bound. This retains the distinction highlighted by the [all-modulus 110 receipt](https://github.com/eliottcassidy2000/math/blob/271f6e214608d0b219ef00d676bc4df6a377d7c4/research/collatz-cheap-square-mark-110-passes-every-finite-modulus.md): sharper height control is not a certificate that the integral pins can or cannot coexist.

## Exact replay

```js
const T=2n**110n,d=(T+3n)/7n,N=(47n*T+253n)/63n,R=[116087327805034338618766548875574n,132260015457299094643484869563620n,852317245016937480988111734748813n,836144557364672724963393414060767n];
function isqrt(n){let x=1n<<BigInt((n.toString(2).length+1)>>1);for(;;){const y=(x+n/x)/2n;if(y>=x)return x;x=y;}}
const root=isqrt(d);
function fl(a,b){const q=a/b;return a%b&&((a<0n)!==(b<0n))?q-1n:q;}
function run(r,J){
 if((r*r-d)%N)throw Error("bad root");
 let P=-r,Q=-N,x=0n,y=1n,bits=0;
 for(let i=0;i<J;i++){
  const a=fl(P+root+(Q<0n?1n:0n),Q),U=a*Q-P,V=(d-U*U)/Q;
  if(!V||V*Q!==d-U*U||V===((i&1)?-1n:1n))throw Error([i,P,Q]);
  if(i&&a<1n)throw Error("sign");
  P=U;Q=V;[x,y]=[a*x+y,x];
  if(i%64===63){const b=x.toString(2).length-64;if(b>0){x>>=BigInt(b);y>>=BigInt(b);bits+=b;}}
 }
 return [bits+x.toString(2).length-1,String(P),String(Q)];
}
const rows=R.map(r=>run(r,2**22));
if(rows.map(x=>x[0]).join()!=="7179737,7181628,7180910,7178851")throw Error(JSON.stringify(rows));
function logs(a,b){const S=10n**30n,J=100n,c=a-b,e=a+b;let f=0n;for(let i=0n;i<J;i++){const v=2n*i+1n;f+=2n*S*c**v/(v*e**v);}const v=2n*J+1n,num=2n*S*c**v,den=v*e**(v-2n)*(e*e-c*c);return [f,f+J+(num+den-1n)/den];}
const [L,U]=logs(2n,1n),[,V]=logs(5n,4n),b=2n*7178851n-2n;
// log(10) = 3 log(2) + log(5/4), with upward bound in the denominator.
if(b!==14357700n || b*L<=4322098n*(3n*U+V))throw Error("digit floor");
```
