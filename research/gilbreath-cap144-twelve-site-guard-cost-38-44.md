# The cap-144 twelve-site word needs 38–44 further CRT guards

The [sharp modular twelve-site word](https://github.com/eliottcassidy2000/math/blob/7af64fbd9bf428986b114003e618931b2ef7fbb2/research/gilbreath-induced-twelve-cycle-sharp-gap-cap-144.md) has a tighter guard-cost bracket than [37–45](https://github.com/eliottcassidy2000/math/blob/9fa6678dca68a547f7b6105638fdf5a0e31bc006/research/hardy-gilbreath-twelve-site-cap144-guard-cost-37-45.md). After the forced classes at 3, 5 and 7, **at least 38** additional odd primes are needed. A verified **44-prime** additional bank blocks all 145 remaining sites. Reversal preserves the cost. This is a CRT blocking result, not a prime tuple found in the integers.

Coordinates are half-slots u, so an actual offset is 2u. For each guard prime p and residue r the plan imposes start ≡ −2r (mod p); no selected position has that residue. The lower search branches on a skipped prime or any legal productive residue for the first twelve further primes (11 through 53). Omitting empty choices loses no lower-bound information. On each branch count the largest remaining hit for each later prime, allow all these maxima to be used disjointly even when they overlap, and sort them by capacity. A prime beyond 341 can cover at most one site. These deliberately generous rules only lower the cost, so excluding a 37-prime plan in the relaxation excludes it in the physical chart. The exact replay visits 24,637 bound checks and certifies 38. The upper certificate verifies coverage directly and does not trust the search that found it.

```js
const W=[0,12,18,36,90,162,227,257,305,323,335,341], H=341, starter=[[3,1],[5,4],[7,2]];
const bank=[[11,6],[13,7],[17,15],[19,7],[23,11],[29,27],[37,4],[31,17],[53,47],[41,5],[71,42],[61,3],[43,20],[79,53],[67,8],[47,37],[59,49],[89,35],[73,23],[113,34],[103,77],[127,38],[137,46],[223,95],[109,13],[181,62],[97,58],[151,146],[199,92],[107,81],[101,19],[179,21],[139,68],[157,101],[283,246],[313,173],[347,158],[293,60],[83,71],[307,222],[173,93],[229,16],[419,123],[167,161]];
const prime=p=>{if(p<2)return false;for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;};
const X=Array.from({length:H+1},(_,x)=>x).filter(x=>!W.includes(x)&&!starter.some(([p,r])=>x%p===r));
if(X.length!==145||bank.length!==44||new Set([...starter,...bank].map(([p])=>p)).size!==47||
   [...starter,...bank].some(([p,r])=>!prime(p)||W.some(x=>x%p===r))||
   X.some(x=>!bank.some(([p,r])=>x%p===r)))throw Error("certificate");
const bit=n=>{let k=0;while(n){n&=n-1n;k++;}return k;};
const Q=Array.from({length:H-10},(_,j)=>j+11).filter(prime);
const O=Q.map(p=>[...Array(p).keys()].filter(r=>W.every(x=>x%p!==r))
  .map(r=>X.reduce((a,x,j)=>x%p===r?a|(1n<<BigInt(j)):a,0n)).filter(Boolean));
function optimistic(j,r,c){
 let remaining=bit(r),caps=[];
 for(let i=j;i<Q.length;i++){let m=0;for(const v of O[i])m=Math.max(m,bit(r&v));if(m)caps.push(m);}
 caps.sort((a,b)=>b-a);
 let u=0;while(remaining>0&&u<caps.length)remaining-=caps[u++];
 return c+u+Math.max(0,remaining);
}
let low=39,checked=0;
function go(j,r,c){
 if(j>=4){checked++;const v=optimistic(j,r,c);if(v>=low)return;if(j>=12){low=v;return;}}
 go(j+1,r,c);for(const a of O[j])if(a&r)go(j+1,r&~a,c+1);
}
go(0,(1n<<BigInt(X.length))-1n,0);
if(low!==38||checked!==24637)throw Error([low,checked]);
```

The additional unresolved interval is 38 through 44, not a claim that either endpoint is the exact optimum. Dickson's conjecture would realize consecutive primes from an admissible progression with the blockers imposed; the certificate by itself only ensures compositeness at the intervening offsets for sufficiently large starts in that progression.
