# Two dyadic–ternary anchors keep every extra prime individually available

The [phase-lock criterion](hardy_chan_pak_exact_cross_prime_phase_obstruction_20261211.md) gives two small universal anchors on Euclid's alternating +2 ladder. For either a=1 or a=2, **every** pin k≡a modulo 2^i3^j leaves a full p-adic address for **each individual** prime p≥11, at any finite depth. The parameter that realizes a target can depend on p. This does not defeat [Nemenyi's obstruction between two extra odd clocks](https://github.com/eliottcassidy2000/math/blob/f8628525f44701bc267278744bc59977377145af/05-knowledge/results/nemenyi_chan_pak_two_odd_clocks_delayed_phase_lock_20261211.md) or [Weil's obstruction after a five-adic pin](https://github.com/eliottcassidy2000/math/commit/b615bbe31fc6c966271f7e4ef405d2abd65ab291).

Indeed the slope numerator 175s(a)=−1750+29988·4^a+59928·9^a is 2·328777 at a=1 and 2·1609·1657 at a=2, with the odd factors prime. Only these primes can have critical slope. Let g be the largest divisor of p−1 using only 2 and 3. The values of 4^g mod p for p=(328777,1609,1657) are (220138,967,1593), with g=(24,24,72). None is one, so no 2–3 pin can freeze that active phase. For any finite requested precisions, [Euclid's parameter bijection](https://github.com/eliottcassidy2000/math/commit/e3d8b17c904bac9772a68608eb408e10d6b326b8) turns the anchors into literal output pins in the stable range.

## The first eight folds and their compatibility graph

For primes p≤1200 the eight critical classes have these exact output pins. In the stable range H(k)=value mod 2L is equivalent to k=r mod L. The pinned output modulo p² is exactly gamma+p·c·y² with y∈F_p.
```
  p      L      r       H mod 2L    gamma      c
 13      6      0            11       117      1
 97     24     10             3      1312     40
109     54     34            75      7340     88
163     81     55           141     19023     24
193     48     38            91     35363     19
769    192    142            75    266940    455
769    192    158           235    290889    207
1153   288    220           423   1149950    237
```
To compute the fold centers, substitute k=r+Lx at a stable representative of r. The first normalized nonconstant digit is quadratic by [Lagrange's local expansion](https://github.com/eliottcassidy2000/math/blob/3ae501fd608fec52925eaed92957a283b402939a/05-knowledge/results/lagrange_chan_pak_odd_prime_clocks_and_13_adic_fold_20261211.md); evaluating at x=0,1,2 and completing the square yields the table. The coefficient c depends on the parameter unit choice, but its square class and the resulting image do not.

Two critical classes are compatible iff their r values agree modulo gcd(L,L′), by CRT. The only nonisolated component is K_(2,2), with sides {97, 769 at r=158} and {109,163}. The other four classes are isolated. Thus among p≤1200 a dyadic–ternary output pin can force at most two odd-prime folds. Over the parameter period 5184 the numbers of classes forcing zero, one, or two are respectively 3800, 1348, 36, so the two-fold fraction is 1/144. These counts refer to pins refining the full phase period; coarser pins cannot force more. They do not include extra five- or seven-adic pins.

## Replay

Trial-factors the anchor numerators, checks every p² image in the table (3,266 count evaluations), and reads the compatibility graph and histogram across the entire phase period.

```js

const A=-445n,B=-10n,C=331066n,D=4284n,E=66378969n,F=59928n,G=240768n;
const pow=(x,k,p)=>{let r=1n;for(;k;k>>=1n,x=x*x%p)if(k&1n)r=r*x%p;return r};
const m=(x,p)=>(x%p+p)%p, v=(x,y,p)=>m(x*pow(y,p-2n,p),p);
const prime=n=>n>1&&Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).every(d=>n%d);
function scan(p){
 const M=p-1n,p2=p*p,qa=(pow(4n,M,p2)-1n)/p,qb=(pow(9n,M,p2)-1n)/p;
 let out=[],a=1n,b=1n;
 for(let r=0n;r<M;r++){
  const dd=v(D,25n,p)*a,ff=v(F,175n,p)*b,s=m(B+dd+ff,p);
  if(!s){
   const t=m(dd*qa+ff*qb,p),exact=Hscaled(r+M,p2)-Hscaled(r,p2), Q=m(exact,p2)/p;
   out.push([Number(r),Number(t),Number(m(Q-M*t,p))]);
  }
  a=a*4n%p;b=b*9n%p;
 }
 return {p:Number(p),crit:out};
}
const den=36750n, exp=[[1n,-445n,6n,false],[1n,-10n,1n,true],[4n,331066n,375n,false],[4n,4284n,25n,true],[9n,66378969n,12250n,false],[9n,59928n,175n,true],[16n,240768n,49n,false]];
function Hscaled(k,P){const p=den*P;return m(exp.reduce((s,[b,c,d,t])=>s+c*(den/d)*(t?k:1n)*pow(b,k,p),0n),p)/den}



const data=[[13,6,0],[97,24,10],[109,54,34],[163,81,55],[193,48,38],[769,192,142],[769,192,158],[1153,288,220]];
const gcd=(a,b)=>b?gcd(b,a%b):a;
function M(L){return 2*L;}
function print([pn,L,rn]){
 const p=BigInt(pn),L0=BigInt(L),r=BigInt(rn+100*L),p2=p*p;
 const b0=Hscaled(r,p2),b1=m(Hscaled(r+L0,p2)-b0,p2)/p,b2=m(Hscaled(r+2n*L0,p2)-b0,p2)/p;
 const c=v(b2-2n*b1,2n,p), b=m(b1-c,p), x=v(-b,2n*c,p), gamma=m(b0+p*(b*x+c*x*x),p2);
 return {p:pn,L,r:rn,modu:M(L),pin:String(Hscaled(r,BigInt(M(L)))),gamma:String(gamma),c:String(c)};
}
const edges=[];
for(let i=0;i<data.length;i++)for(let j=0;j<i;j++)if(data[i][0]!==data[j][0]&&(data[i][2]-data[j][2])%gcd(data[i][1],data[j][1])===0)edges.push([j,i]);
let l=1;for(const a of data)l=l*a[1]/gcd(l,a[1]);let max=0,s=Array(9).fill(0),example=[];
for(let k=0;k<l;k++){let n=data.filter(([p,m,a])=>k%m===a).length;s[n]++;if(n>max){max=n;example=[k];}else if(n===max&&example.length<10)example.push(k);}

const rows=data.map(print);
let foldChecks=0;
for(let i=0;i<data.length;i++){
 const [p,L,r]=data[i],P=BigInt(p),Q=P*P,base=BigInt(r+100*L),z=rows[i];
 const observed=new Set(), expected=new Set();
 for(let x=0n;x<P;x++){
  observed.add(String(Hscaled(base+BigInt(L)*x,Q)));
  expected.add(String(m(BigInt(z.gamma)+P*BigInt(z.c)*x*x,Q)));
  foldChecks++;
 }
 if(observed.size!==(p+1)/2||[...observed].some(y=>!expected.has(y)))throw Error("fold image");
}
function factors(n){const result=[];for(let p=2n;p*p<=n;p++)if(n%p===0n){result.push(p);while(n%p===0n)n/=p;}if(n>1n)result.push(n);return result;}
const universal=[];
for(const k of [1n,2n]){
 const s=-1750n+29988n*4n**k+59928n*9n**k;
 for(const p of factors(s).filter(p=>p>=11n)){
  let rem=p-1n,g=1n;while(rem%2n===0n){rem/=2n;g*=2n;}while(rem%3n===0n){rem/=3n;g*=3n;}
  const a=pow(4n,g,p);if(a===1n||4284n%p===0n)throw Error("anchor");
  universal.push([String(k),String(p),String(g),String(a)]);
 }
}
console.log({rows,edges,l,max,s,example,foldChecks,universal});
```
