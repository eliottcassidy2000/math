# The four-prime two-moment collision has exactly two banks, without a cutoff

The [literal two-moment alias](https://github.com/eliottcassidy2000/math/blob/1346c4031392741fd36523c1b06240abc63f8be2/research/gilbreath-clean-prime-two-moment-alias-clearance-reversal.md) gives the clean banks $\{743,761,3037,14207\}$ and $\{617,1181,1831,21727\}$ for the eleven-mark shift-30 wheel. These are **the only four-prime banks** with those exact one- and two-site survivals, even allowing arbitrarily large primes. The two-bank clearance reversal is therefore the full ambiguity of this particular moment pair among four-prime banks. This is an inverse result for one specified pair of moments, not a uniqueness claim at other moments or at other bank sizes.

## Inversion by the two smallest denominators

Write $S_i=\prod_{j=1}^r(1-i/a_j)$ for $i=1,2$, where eligible-residue counts $a_j$ are ordered. For a remaining $s$-slot bank with single-site survival $L$, its smallest eligible count $a$ satisfies
$$
a\le s/(1-L).
$$
Indeed $1-L$ is at most the sum of its $s$ deletion weights, each at most $1/a$. Once a slot is named, divide out its survival factor to apply the same bound to the remaining slots. This is a finite bound depending on the actual moment, not a prime ceiling.

In a four-slot bank, name the smallest two denominators $a,b$. The remaining pair has one- and two-site survivals
$$
V_1=\frac{S_1}{(1-1/a)(1-1/b)},\qquad
V_2=\frac{S_2}{(1-2/a)(1-2/b)}.
$$
If $x,y$ are the two remaining deletion rates, then
$$
xy=(V_2-2V_1+1)/2,\qquad x+y=1+xy-V_1.
$$
The remaining two eligible counts are therefore the roots of a single quadratic with product $1/(xy)$ and sum $(x+y)/(xy)$. Integer product and sum, square discriminant, ascending order, and primality in the shifted labels are all checked. The same procedure works at any fixed bank size by bounding and naming all but the last two counts. A bank of size three needs only one guessed count. This is the two-moment counterpart of the [single-mean divisor inverse](https://github.com/eliottcassidy2000/math/blob/6a6fe2492f6c56ef7d1300225d31cbb0ff9ca8f2/research/gilbreath-clean-pair-diophantine-inverse-fixed-mean.md).

For the source moments the bounds give $a\le1291$ and $b\le99845$. Since the primes are above 335, the eligible counts are even and at least 326. Exactly 43,264 prime pairs for the first two slots are tested. Three pass the integer sum/product screens. One of these is the already recovered bank $\{617,1181,1831,21727\}$ proposed with 1831 in the second slot, where the order check rejects it. The remaining two yield precisely the advertised banks, with no restriction imposed on the two larger prime labels.

```js
const banks=[[743,761,3037,14207]];
const A=banks[0].map(q=>BigInt(q-11)),mul=x=>x.reduce((x,y)=>x*y,1n);
const D=mul(A),N1=mul(A.map(a=>a-1n)),N2=mul(A.map(a=>a-2n));
const aMax=Number(4n*D/(D-N1));
function cap(a){const e=D*(a-1n)-N1*a;return e<=0n?0:Number(3n*D*(a-1n)/e);}
let max=0;for(let a=326;a<=aMax;a++)max=Math.max(max,cap(BigInt(a)));
const bad=new Uint8Array(max+12);for(let p=2;p*p<bad.length;p++)if(!bad[p])for(let q=p*p;q<bad.length;q+=p)bad[q]=1;
function sqrt(n){if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y;}}
function prime(n){if(n<2n)return false;for(let k=2n;k*k<=n;k++)if(n%k===0n)return false;return true;}
let result=[],probes=0, integral=0;
for(let i=326;i<=aMax;i++)if(!bad[i+11]){
 const a=BigInt(i);
 const stop=cap(a);
 for(let j=i+2;j<=stop;j+=2)if(!bad[j+11]){
  probes++;
  const b=BigInt(j),d1=D*(a-1n)*(b-1n),d2=D*(a-2n)*(b-2n),n1=N1*a*b,n2=N2*a*b;
  const d=d1*d2, u=n2*d1-2n*n1*d2+d; 
  if(u<=0n||2n*d%u)continue;
  const sumN=2n*d+u-2n*n1*d2;
  if(sumN%u)continue; integral++;
  const sum=sumN/u,prod=2n*d/u,disc=sum*sum-4n*prod;
  if(disc<=0n)continue;const h=sqrt(disc);if(h*h!==disc||(sum-h)%2n)continue;
  const c=(sum-h)/2n,e=(sum+h)/2n;
  if(c<=b||!prime(c+11n)||!prime(e+11n))continue;
  result.push([a,b,c,e].map(x=>String(x+11n)));
 }
}
if(aMax!==1291||max!==99845||probes!==43264||integral!==3||
 result.map(z=>z.join()).join("|")!=="617,1181,1831,21727|743,761,3037,14207")
 throw Error("inverse census");
```

This is finite wheel arithmetic; it asserts neither endpoint primality nor prime-gap density.
