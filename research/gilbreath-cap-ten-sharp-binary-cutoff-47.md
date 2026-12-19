# Forty-seven cap-ten gaps suffice for a binary Gilbreath apex

**Theorem (finite wheel, unconditional).** A window of at least **47** gaps between consecutive primes above 19, with every ordinary gap ≤10, has half-gap apex in {0,1}. In fact it holds for any increasing list of prime labels with this gap cap. In the wheel model 47 is sharp: there is a 46-gap word with apex 2 whose full endpoint tuple is admissible at every prime. Its realization by actual consecutive primes remains conditional.

This closes the bounded-cap case beyond [the 31-gap height-three census](https://github.com/eliottcassidy2000/math/blob/0208ad50dc1a2bf8d4bfaae670a0a10132903cc5/research/hadamard-gilbreath-cap-ten-complete-wheel-pentagon-census.md) and [the necessary period-32 screen](https://github.com/eliottcassidy2000/math/blob/d22c66dff9c2236e6c6861b78fa633bbdda6998f/research/shannon-gilbreath-cap-ten-32-periodic-hot-parity.md). The key extra calculation is to propagate the parity *from the specific contributing cone*, not search all period-32 patterns.

## Case split and reduction

Let a be the half-gap word, b=Da, c=Db, D adjacent absolute difference, and let Δ denote the binary difference. Write h=a mod 2. The period-screen proof classifies the only remaining hot apex, namely 2:

- If c is already entirely even, Δ²h=0, so h has period 2. If the two phases differ, each b is odd and hence equals 1 (value 3 is ruled out by mod 3); this gives apex zero. If h is constantly even, the ordinary gaps 4 and 8 must alternate modulo 3, again giving zero beyond the first derived row. Finally if h is constantly odd, the ordinary gaps are 2,6,10. The wheel through 19 allows at most **28** successive such gaps, as verified below.
- Otherwise there is a first zero parity row s≥1 in the c triangle. Set w=s+2. A hot apex requires at least one contributing cone with exactly w original gaps on the pentagon and actual half-gap apex 3. Also Δ^w h=0 throughout the complete window; and 3≤w≤31 by the complete wheel. Conversely, for searching an upper bound it suffices to enumerate every such core, extend with the necessary parity equation and wheel constraints, and evaluate the final integer apex exactly.

The parity equation is monic in **both** boundary bits. Its stencil uses j with j a submask of w. Thus either next outer parity bit is determined by the preceding w bits, and a named oriented cone determines both parity rays. Enumerate the left and right possible half-gaps with that parity and keep a separate mask of surviving starts at every odd prime through 19. A pair of extensions glues iff these masks have nonempty intersection for every prime. Search termination is elementary: the 2310 wheel has a periodic run with no admissible step ≤10, so an extension cannot wind round arbitrarily often. Reversal is not identified unless the literal word is the same. Distinct occurrences of a core in one final word are deduplicated.

## Exact finite results

For w from 3 through 31, the maximum hot lengths are
```
7,33,21,27,28,29,17,28,22,31,30,28,30,31,31,46,29,31,34,
33,37,33,39,33,46,38,34,32,40.
```
That is already bounded by 46 on the wheel through 19. A 46-gap example for w=27 is the following **half-gap** word:
```
5123432151545151545154545433243533432123151215
```
Its 47 offsets have span 292, and fill none of the residue fields at primes ≤47; larger primes are automatic. The occupied residue counts at primes 2,3,5,…,47 are respectively 1,2,4,6,10,12,16,18,22,27,28,32,30,35,33. (These counts can also be recovered by accumulating twice the printed word.) As in the [31-gap CRT fence](./gilbreath-pentagon-extremizer-sharp-composite-blocker-wheel.md), assign each intervening hole a separate sufficiently large prime blocker. This gives a fixed admissible Dickson family whose simultaneous primality would realize this local extremizer. No occurrence is claimed.

## Standalone replay (JavaScript)

```js

const W0=3,M=2310;
const ps=[3,5,7,11,13,17,19];
const unit=Array.from({length:M},(_,i)=>[2,3,5,7,11].every(p=>i%p));
const words=new Set;
function walk(end,last,w){if(w.length>=W0&&w.length<=31){
 const t=w.length-2;let bit=0;for(let j=0;j<=t;j++)if((j&t)===j&&Math.abs(w[j+1]-w[j])===4)bit^=1;
 if(bit)words.add(w.join(""));
}
if(w.length===31)return;
for(const h of [1+(last+3)%5,1+last%5]){const e=(end+2*h)%M;if(unit[e])walk(e,h,w.concat(h));}}
for(let r=0;r<M;r++)if(unit[r])for(let h=1;h<=5;h++)if(unit[(r+2*h)%M])walk((r+2*h)%M,h,[h]);
const sub=(m,v,p)=>m&~(1n<<BigInt(((-v%p)+p)%p));
function plus(m,v){const q=[];for(let i=0;i<m.length;i++){const t=sub(m[i],v,ps[i]);if(!t)return null;q.push(t)}return q;}
const summary={};
for(const string of words){
 const a=Array.from(string,Number),w=a.length;
 let st=0;let masks=ps.map(p=>((1n<<BigInt(p))-1n)&~1n);
 for(const v of a){st+=2*v;masks=plus(masks,st);if(!masks)break;}if(!masks)continue;
 let S=summary[w]??={cores:0,max:-1,count:0,examples:new Set()};
 S.cores++;
 const coeff=Array.from({length:w+1},(_,i)=>i).filter(i=>(i&w)===i);
 let parity=new Map(a.map((v,i)=>[i,v&1]));
 function sides(sign){
  let layers=[[sign<0?0:st,masks,[]]],all=[],t=0;
  while(layers.length){
    all.push(...layers);
    let pos=sign<0?-t-1:w+t;
    if(sign<0)parity.set(pos,coeff.filter(j=>j!==0).reduce((b,j)=>b^parity.get(pos+j),0));
    else parity.set(pos,coeff.filter(j=>j!==w).reduce((b,j)=>b^parity.get(pos-w+j),0));
    const next=[];
    for(const [e,m,g] of layers)for(let x=1;x<=5;x++)if((x&1)===parity.get(pos)){
      const v=e+2*sign*x,q=plus(m,v);if(q)next.push([v,q,g.concat(x)]);
    }
    t++;layers=next;
  }
  return all;
 }
 const L=sides(-1),R=sides(1);
 for(const [_,ma,l] of L)for(const [__,mb,r] of R){
   const v=w+l.length+r.length;if(v<Math.max(w+1,S.max)||ma.some((m,i)=>!(m&mb[i])))continue;
   const word=l.slice().reverse().concat(a,r);let t=word;
   while(t.length>1)t=t.slice(1).map((h,i)=>Math.abs(h-t[i]));
   if(t[0]!==2)continue;
   if(v>S.max){S.max=v;S.examples.clear();}
   S.examples.add(word.join(""));
 }
}
const out={};for(const [w,{cores,max,examples}] of Object.entries(summary))out[w]={cores,max,count:examples.size,example:[...examples][0]};
console.log(out);
if(Math.max(...Object.values(out).map(x=>x.max))!==46)throw Error("max");

const oddPrimes=[3,5,7,11,13,17,19];
const period=oddPrimes.reduce((a,b)=>a*b,1);
const allowed=new Uint8Array(period).fill(1);
for(const p of oddPrimes)for(let i=(p-1)/2;i<period;i+=p)allowed[i]=0;
// Odd labels 3,5,7,9,11 form a break of five consecutive forbidden positions.
for(let i=1;i<=5;i++) if(allowed[i])throw Error("broken reset");
let dp=new Uint16Array(period), maximum=0;
for(let i=6;i<6+period;i++){
  const r=i%period;
  if(!allowed[r]){dp[r]=0;continue;}
  dp[r]=1+Math.max(...[1,3,5].map(f=>dp[(i-f)%period]));
  maximum=Math.max(maximum,dp[r]);
}
if(maximum!==29)throw Error("odd-gap path length");
```

The all-odd dynamic program counts vertices, so maximum 29 is maximum 28 gaps. The conditional 46-gap sharpness and the unconditional 47-gap binary result concern interior windows; they do not establish an eventual cap at the wall from 2.
