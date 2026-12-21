# Exact entry to the cyclic parity clock on adjacent-survivor wheels

The [binary-amplitude replay for consecutive wheel survivors](https://github.com/eliottcassidy2000/math/blob/a95c644b84990f400d93f5506e3a0a14540618c7/research/riemann-gilbreath-consecutive-wheel-survivors-cooling.md) computes when the row first uses only 0 and 1. That is **not** when it first becomes periodic in depth. The exact transient on each of those seven wheels is the largest power of two dividing its survivor count, independent of the early cooling depth. More generally that power is an all-wheel lower bound even if cooling is not known.

## An odd half-gap sum forces the entire transient

For an even squarefree wheel of circumference 2M, with M odd, the positive cyclic half-gaps sum to M. Put their binary word into P(z) in F₂[z]/(z^N−1), N the survivor count. Then P(1)=1: the word is a unit on the entire (z+1)-primary component. Write N=Dm where D is a power of two and m odd. Absolute difference reduces mod two to multiplication by 1+z (reversing spatial orientation if needed). On the local component F₂[z]/(z+1)^D it sends a unit to zero **for the first time at D**, not earlier. That nilpotent component cannot recur, so the integer wheel row cannot be periodic in depth before D. On all other factors multiplication is invertible. If a row is binary by depth D, parity is the whole state at D and the integer row starts its periodic orbit exactly there. All seven documented cooling depths satisfy this condition.

## Which tail modes survive?

At depth D the binary word is b_i=P_i XOR P_(i+D), by Frobenius. Split it into D lanes spaced D sites apart. Applying D further differences multiplies each lane by 1+z in F₂[z]/(z^m−1). The gcd of the lane polynomials and z^m−1 is exactly z+1 on **all seven** wheels tested. Consequently every nontrivial odd-period factor is represented somewhere in the lanes, a stronger statement than [nonzero persistence](https://github.com/eliottcassidy2000/math/blob/d6df59c1ab320b61507cea6f353ccaa6b395caaf/research/lagrange-gilbreath-consecutive-wheel-parity-survival-renewal.md).

```
last wheel prime   D       ones at D    exact eventual period
3       2       0       1
5       8       0       1
7       16       16       48
11       32       218       480
13       128       2726       524160
17       2048       42184       8386560
19       4096       758872       not computed
```
For m≤45 the code computes the least order of 1+z on the squarefree active quotient by direct iteration (at most 4,095 steps). This is the odd part of the full period since it is the order of the D-step map. The code then checks the full D times that period, stripping powers of two when permitted. For the 19-wheel, a companion calculation folds the original parity polynomial modulo z^405−1 and gets gcd 1. Thus all nontrivial primary components have full multiplicity D, and the even part of its exact period is D=4096: for any odd exponent o the polynomial (1+z)^o−1 has only simple roots where 1+z is nonzero, by its derivative. No claim is made here about the 19-wheel odd period.

## Replay

```js
const result=(()=>{
const primes=[2,3,5,7,11,13,17,19];let M=2, result=[];
function rem(a,b){const bl=b.toString(2).length;while(a!==0n&&a.toString(2).length>=bl){a^=b<<BigInt(a.toString(2).length-bl);}return a;}
function gcd(a,b){while(b)[a,b]=[b,rem(a,b)];return a;}
for(let j=1;j<primes.length;j++){
 M*=primes[j];const odd=new Uint8Array(M>>1);
 for(const q of primes.slice(1,j+1))for(let n=q;n<M;n+=2*q)odd[n>>1]=1;
 const N=primes.slice(1,j+1).reduce((a,x)=>a*(x-1),1),t=new Uint8Array(N);let a=0, last=0;
 for(let i=1;i<odd.length;i++)if(!odd[i]){t[a++]=(i-last)&1;last=i;}t[a++]=(odd.length-last)&1;
 if(a!==N||t.reduce((u,v)=>u^v,0)!==1)throw Error("parity");
 const D=N&-N,m=N/D;let g=(1n<<BigInt(m))|1n;
 for(let r=0;r<D&&g!==3n;r++){let p=0n;for(let i=r,k=0;i<N;i+=D,k++){const v=t[i]^t[(i+D)%N];if(v)p|=1n<<BigInt(k);}g=gcd(g,p);}
 if(primes[j]===19){let q=0n;const l=new Uint8Array(m);for(let i=0;i<N;i++)l[i%m]^=t[i];for(let i=0;i<m;i++)if(l[i])q|=1n<<BigInt(i);if(gcd(q,(1n<<BigInt(m))|1n)!==1n)throw Error('initial gcd');}const degree=g.toString(2).length-1;
 let oddPeriod=null;
 if(m<=45){
  let p=1n,n=0;
  const F=((1n<<BigInt(m))|1n),mask=F^1n;
  // Component polynomial (z^m+1)/g via exact long division.
  let f=0n,b=F,gb=g.toString(2).length-1;
  while(b){const d=b.toString(2).length-1-gb;if(d<0)throw Error("divide");f|=1n<<BigInt(d);b^=g<<BigInt(d);}
  p=rem(p,f);
  let x=p;do{x=rem(x^(x<<1n),f);n++;if(n>100000)throw Error("period");}while(x!==p);
  oddPeriod=n;
 }
 let period=null, ones=0;
 const b0=t.map((bit,i)=>bit^t[(i+D)%N]); ones=b0.reduce((x,y)=>x+y,0);
 function shiftPower(a,q){let s=1;while(q){if(q&1){a=a.map((x,i)=>x^a[(i+s)%N]);}s=(2*s)%N;q=Math.floor(q/2);}return a;}
 const equal=(a,b)=>a.every((x,i)=>x===b[i]);
 if(oddPeriod!==null){
  period=D*oddPeriod;
  if(!equal(shiftPower(b0,period),b0))throw Error("not a period");
  while(period%2===0&&equal(shiftPower(b0,period/2),b0))period/=2;
 }
 result.push({ones,period,wheel:primes[j],M,N,D,m,g:g.toString(16),degree,oddPeriod});
}
return result;
})();
console.log(result);
```
The [dyadic mass-collapse example](https://github.com/eliottcassidy2000/math/blob/e9e7e4ed001953a0630f82a52d372139c9cbe3c1/research/hardy-gilbreath-wheel-admissible-dyadic-mass-collapse.md) does not contradict these periodic clocks: it skips survivors, while this calculation takes every survivor in order. Conversely actual consecutive primes skip composites, so these exact clocks are not statements about prime renewal. The [marked two-apex Lucas tensor](https://github.com/eliottcassidy2000/math/blob/80ded4d2d31ea96c8d7f9d1deded57d5d48e9c64/research/weil-odd-prime-gilbreath-two-apex-lucas-carry-tensor.md) and the [right-edge divisibility transfer](https://github.com/eliottcassidy2000/math/blob/a7bd78baf5253eddfd2d9db281d0580107aa5f77/research/lagrange-gilbreath-right-edge-divisibility-horizontal-transfer.md) both motivate retaining the full phase; here the nilpotent and recurrent phases can be separated exactly.
