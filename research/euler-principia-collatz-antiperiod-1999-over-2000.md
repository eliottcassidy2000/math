# Short full antiperiods through 1999/2000 of a Collatz clock

Extending [Shannon's classifier](https://github.com/eliottcassidy2000/math/blob/c43ebb2ef37524f475e3c2761d38cf8887549165/research/shannon-principia-collatz-short-antiperiod-complete-finite-closure.md), let p>q>=1 be coprime, D=2^p−3^q>1, z^q=2^(-1), and z^p=3^(-1) modulo D. For 0<m<1999p/2000, z^m=−1 occurs only at (3,1,2), (5,3,2), (8,5,6); the same source verifies existence. [Kaczynski's numerator replay](https://github.com/eliottcassidy2000/math/blob/8a13352b6c63b556d5f2aa9cbd27f448e4e54b9c/research/collatz-short-antiperiod-299-over-300-and-null-carries.md) excludes an integer cycle at those three clocks, so the consequence extends to the enlarged range. This is not a general Collatz proof.

The antiperiod forces D | 2^m−(−1)^q, hence D/2^p<=2^(1−p/2000). For p>=10^15 the same Matveev lower bound log(D/2^p)>−10^9(1+log p) wins at the endpoint and wins thereafter by comparing derivatives. For smaller p, the carrier a/b in the script is coprime, has b>10^15 and satisfies 2·10^15 |a log 3−b log 2|<log 3. Thus |p log 2/log 3−q|>1/(2b), but the size constraint for p>=128000 gives |p log 2/log 3−q|<=2^(2−p/2000)<=2^−62<1/(2b). The logarithm certifier has error at most 181 scaled units: the 180 floors contribute under 180 and the positive omitted tail contributes under one by geometric summation. Below the threshold, only the largest q with 3^q<2^p can work, since reducing q gives D>(2/3)2^p>2^(p−1)+1 for p>=3; for p=2 there is no smaller positive q.

```js
const S=10n**100n, a=5750934602875680n, b=9115015689657667n, P=10n**15n;
const abs=x=>x<0n?-x:x, gcd=(a,b)=>b?gcd(b,a%b):a;
function log(d){
  let s=0n;
  for(let i=0n;i<180n;i++){let j=2n*i+1n;s+=2n*S/(d**j*j);}
  return s;
}
const x=log(3n), y=log(2n);
if(gcd(a,b)!==1n||b<=P||2n*P*(abs(a*y-b*x)+181n*(a+b))>=y||2n*b>=2n**62n)
  throw Error("carrier");
const hits=[];let s=1n,q=0;
for(let p=2;p<128000;p++){
  const two=1n<<BigInt(p);
  while(s*3n<two){s*=3n;q++;}
  if(!q||gcd(p,q)>1)continue;
  const D=two-s,max=Math.floor((1999*p-1)/2000);
  if(D<=1n||D>(1n<<BigInt(max))+1n)continue;
  let d=2n%D;
  for(let m=1;m<=max;m++){
    if((d+(q%2?1n:-1n))%D===0n)hits.push([p,q,m]);
    d=2n*d%D;
  }
}
if(JSON.stringify(hits)!=="[[3,1,2],[5,3,2],[8,5,6]]")throw Error("replay");
```
