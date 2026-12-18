# Two exact moments and every strict comparison still miss the apex on actual primes

This resolves the real-prime test left by the [width-six moment hierarchy](https://github.com/eliottcassidy2000/math/blob/e1956704f637a89c930e83fc6eb512dca7461033/research/heraclitus-gilbreath-moment-hierarchy-width-five-six.md). Two **genuine runs of seven consecutive primes** have the same endpoints in half-gap coordinates, the same first two exact site moments, and the same complete tie-free comparison tape, yet one has apex 7 and the other 4.

| initial prime | successive half-gaps | free cumulative half-offsets | apex |
|---:|---|---|---:|
| 39,108,929 | 1,23,3,13,2,15 | 24,27,40 | 7 |
| 88,757,099 | 1,21,8,9,3,15 | 22,30,39 | 4 |

Both have initial half-gap 1, last half-gap 15, and half-span 57, so the pinned offsets are 0,1,42,57. The free triples have sum 91 and sum of squares 2905. The complete sign tape, taking right minus left, is `+-+-+ / --++ / +-+ / +- / +`. They also have the same **relative** occupied offset sets at 3 and 5; their sets at 7 differ. Parity of the apex changes, so this observation does not even determine its Rule-90 bit.

## Independent local verification

```js
const ex=[
 [39108929,39108931,39108977,39108983,39109009,39109013,39109043],
 [88757099,88757101,88757143,88757159,88757177,88757183,88757213]
];
function prime(v){if(v<2)return false;for(let p=2;p*p<=v;p++)if(v%p===0)return false;return true;}
const out=ex.map(L=>{
 const hits=[];for(let x=L[0];x<=L.at(-1);x++)if(prime(x))hits.push(x);
 if(String(hits)!==String(L))throw Error("not consecutive");
 let g=L.slice(1).map((x,i)=>(x-L[i])/2),s=[];
 while(g.length>1){const a=g.slice(1).map((x,i)=>x-g[i]);s.push(a.map(x=>x>0?"+":x<0?"-":"0").join(""));g=a.map(Math.abs);}
 return [s.join("/"),g[0]];
});
if(JSON.stringify(out)!==JSON.stringify([["+-+-+/--++/+-+/+-/+",7],["+-+-+/--++/+-+/+-/+",4]]))throw Error("wrong tape");
```

## Exact census to 100 million

A sieve of all 5,761,448 width-six odd-prime windows wholly below 100,000,000 gives 3,519,661 distinct pinned-moment keys. Deduplicating identical offset tapes leaves 97,765 unordered pairs with matching key and different offsets. Of these, 79,643 have different apices, but only **one** retains every comparison sign, the pair above. Hashes are only addresses: all collisions are resolved by comparing the exact integer key and all shape coordinates. Thus this also establishes no earlier pair of these two kinds *within this finite search* when both starting primes are at most the second displayed start. No unconditional assertion is made for wider ranges or absolute endpoint controls.

```js

function run(X,w){
const C=new Uint8Array((X+1)>>1); C[0]=1;
for(let p=3;p*p<=X;p+=2)if(!C[p>>1])for(let j=(p*p)>>1;j<C.length;j+=p)C[j]=1;
const P=new Uint32Array(7000000);let n=0;for(let i=1;i<C.length;i++)if(!C[i])P[n++]=2*i+1;
let win=n-w, len=1;while(len<1.8*win)len*=2;const H=new Uint32Array(len), mask=len-1;
function key(i){const p=P[i], a=(P[i+1]-p)>>1,b=(P[i+2]-p)>>1,c=(P[i+3]-p)>>1,d=w===6?(P[i+4]-p)>>1:0,e=(P[i+w-1]-p)>>1,f=(P[i+w]-p)>>1;return [a,e,f,b+c+d,w===6?b*b+c*c+d*d:0,b,c,d]}
function codes(i){const Y=Array.from({length:w},(_,t)=>(P[i+t+1]-P[i+t])>>1);let A=Y.slice(),s=0,ties=0;
while(A.length>1){let B=[];for(let j=1;j<A.length;j++){let v=A[j]-A[j-1];s=3*s+Math.sign(v)+1;ties+=v===0;B.push(Math.abs(v));}A=B;}return [s,A[0],ties,Y];}
function hash(K){let h=0x1357ace;for(let t=0;t<5;t++){h^=Math.imul(K[t]+0x9e3779b9,0x85ebca6b); h=Math.imul(h^(h>>>15),0xc2b2ae35);}return (h^(h>>>16))&mask;}
let distinctKeys=0, distinctTapePairs=0, unequalApex=0, sameSigns=0, strict=0, examples=[], first=null,best=null,spanMin=Infinity,maxStart=Infinity;
for(let i=0;i<win;i++){
 const K=key(i);let h=hash(K),dupe=false,newKey=true, pairs=[];
 for(;H[h];h=(h+1)&mask){
   const j=H[h]-1,J=key(j);if(K[0]!==J[0]||K[1]!==J[1]||K[2]!==J[2]||K[3]!==J[3]||K[4]!==J[4])continue;
   newKey=false;if(K[5]===J[5]&&K[6]===J[6]&&K[7]===J[7]){dupe=true;continue;}
   pairs.push(j);
 }
 if(!dupe)for(const j of pairs){distinctTapePairs++;const a=codes(j),b=codes(i);
   if(a[1]===b[1])continue;unequalApex++;
   if(a[0]!==b[0])continue;sameSigns++;if(!a[2]&&!b[2])strict++;
   const ex={P:[P[j],P[i]],span:K[2],mom:[K[3],K[4]],a,b};if(examples.length<10)examples.push(ex);if(!first)first=ex;
   if(K[2]<spanMin){best=ex;spanMin=K[2];}
 }
 if(!dupe)H[h]=i+1;if(newKey)distinctKeys++;
}
return {w,n,win,distinctKeys,distinctTapePairs,unequalApex,sameSigns,strict,examples,best};
}
const r=run(100000000,6);
if(JSON.stringify([r.win,r.distinctKeys,r.distinctTapePairs,r.unequalApex,r.sameSigns,r.strict])!==
   "[5761448,3519661,97765,79643,1,1]")throw Error("scan totals");
console.log(r.examples);
```

## A transport to all larger widths, for templates

There is a separate deterministic padding lemma. Start with a strict signed collision with equal first two moments, and append the same new gap M to each tape. Choose M larger than both sums of the old right-edge rows. The new right-edge entry at row r+1 is M minus the sum of the old right-edge entries in rows 0 through r. Thus every new comparison is strict and positive, while all old comparisons persist. All new cumulative offsets agree, so the moments stay equal. Repeating t times turns the original right-edge difference vector e into the apex difference
```
(-1)^t sum_j binom(w+t−2−j,t−1) e_j,   t>=1.
```
The binomial counts increasing chains of the cumulative-sum transformation, and w is the original gap width. The genuine width-six pair above has e=(0,1,−4,0,2,3). The sum is (t^4−10t^3−37t²+22t+72)/24. Its numerator has no positive integer root: a positive root would divide 72 and the twelve positive divisors all give nonzero values. So the collision persists as a strict integer template at **every width ≥6**, with identical first two moments and endpoint marks. Padding does not assert that the newly added sites remain consecutive primes.

This is a counterexample to recovering a finite local apex from the indicated statistics, not to the prime-2 leading-one conjecture.
