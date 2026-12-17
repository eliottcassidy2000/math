# Minimum high-band zero-test bank at every safe scan length

The [pruned-bank rank and thinning theorem](https://github.com/eliottcassidy2000/math/blob/e322bae8ce98be514147c6b6f288a547a52bc164/research/weil-gilbreath-pruned-high-band-bank-rank-and-unique-thinning.md) gives a 30-band optimum at the end of the 40-band bank's safe horizon. The same interval representation gives **both the exact minimum size and the number of minimum banks for every shorter horizon**. Unlike the end-of-horizon answer, a shorter horizon need not have a unique minimum.

Use the pinned notation L=2^b, with A=binom(q−b,k) forced starts at low address 0 in blocks of high weight k, and B=binom(q−b−1,k−1) blocks of even high part of weight k−1, each with allowed starts 1,2,4,…,L/2. The identities here hold when all the residue lane lengths are in [1,L]. Let l be their minimum, so for H consecutive endpoints and P low addresses, l=floor((H+P−1)/P).

For each even weight-(k−1) block write r for its minimum number of required starts and m for its number of optimal selections. The answer for the full bank is

    minimum size = A+B r,
    number of minimum banks = m^B.

The values r,m are as follows, with t=floor(log₂ l) whenever l<L/2:

| Lane length | r | m |
|---|---:|---:|
| l≥L−1 | 1 | 1 |
| L/2≤l≤L−2 | 2 | b−ceil(log₂(L−l)) |
| l<L/2 and l=2^(t+1)−1 | b−t | 1 |
| l<L/2 and l<2^(t+1)−1 | b−t+1 | t+1−ceil(log₂(2^(t+1)−l)) |

This counts marked band choices, not arbitrary changes of measurement basis or edits at individual endpoints.

## One lane certifies all longer lanes

For any fixed set of starts A', the union of its length-l integer intervals, enlarged on the right by j sites, equals the union of its length-(l+j) intervals. Thus equality of the retained and original unions at the shortest occupied lane implies equality on all longer lanes, regardless of the translation of their origin. Conversely the shortest lane is a separate component of the direct lane decomposition and must have equality. It is incorrect to use the longest lane to price the entire joint bank.

In each block of high weight k, only its own start at zero reaches low address l−1. So every such start is compulsory; all overflow from the preceding even block falls inside the interval that compulsory start already covers. No other block covers the *inside* of the even weight-(k−1) blocks. Each such block can therefore be optimized independently after clipping its intervals at L.

## Cover the dyadic starts

For l≥L−1 the first start at 1 covers all [1,L); it is compulsory because it is the only start hitting 1. If L/2≤l≤L−2, it needs exactly one companion, and any power of two v≥L−l suffices. Such v is at most L/2 so its interval meets or touches the first. Counting these powers gives the second row.

If l<L/2, the intervals with starts 1,2,…,2^(t+1), restricted to powers of two, form the first connected component. All the starts above 2^(t+1) are isolated and compulsory. In the first component the two extreme starts are compulsory, since neither end can be covered by another. They suffice alone exactly when l=2^(t+1)−1. Otherwise one intermediate power v with 2^(t+1)−l≤v≤2^t suffices. The upper allowed power 2^t always works; the bounds express the two required overlaps, and the resulting cover is minimal. Adding the isolated starts and counting intermediate choices proves the remaining rows.

For q=8,k=3,b=2,P=256, the bank cannot be thinned at all through H=512; from H=513 through 769 its unique minimum has 30 bands. For q=10,k=3,b=4 and shortest lane length 6, the minimum is **50 bands**, with **1,024 distinct optimal banks**. The two choices in each even block are intermediate start 2 or 4. Thus minimizer uniqueness at the previous horizon does not extend to all lengths. None of this compresses the individual prime-driver observations or proves a prime parity floor.

## Replay

Exhaustively checks all subsets of the powers-of-two starts for 510 block-width/lane-length pairs and prints both named examples.

```js
console.log((()=>{
const N=(a,b)=>{if(b<0||b>a)return 0;let x=1;for(let i=1;i<=b;i++)x=x*(a+1-i)/i;return x};
function small(b,l){
 const L=2**b,t=Math.floor(Math.log2(l));
 if(l>=L-1)return [1,1];
 if(l>=L/2)return [2,b-Math.ceil(Math.log2(L-l))];
 if(l===2**(t+1)-1)return [b-t,1];
 return [b-t+1,t+1-Math.ceil(Math.log2(2**(t+1)-l))];
}
function audit(){
 let W=0;
 for(let b=1;b<=8;b++)for(let l=1;l<=2**b;l++){
  const L=2**b,F=[];
  for(let i=0;i<b;i++){const a=2**i;let z=0n;for(let j=a;j<Math.min(L,a+l);j++)z|=1n<<BigInt(j);F.push(z)}
  const target=F.reduce((a,b)=>a|b,0n);let best=Infinity,count=0;
  for(let m=1;m<L;m++){
   let v=0n,q=0;for(let i=0;i<b;i++)if(m>>i&1){v|=F[i];q++}
   if(v===target&&q<=best){if(q<best){best=q;count=0}count++}
  }
  if(small(b,l).join()!==[best,count].join())throw Error([b,l,best,count,small(b,l)]);
  W++;
 }
 return W;
}
return {checked:audit(),named:[1,2,3,4].map(l=>[l,20+10*small(2,l)[0],small(2,l)[1]**10]),wider:[4,5,6,7,8,15,16].map(l=>[l,...small(4,l)])};
})())
```
