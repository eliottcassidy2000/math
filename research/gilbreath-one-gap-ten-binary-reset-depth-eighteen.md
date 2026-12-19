# One gap of ten: sharp admissible binary reset at depth 18

Extend the [four-fold cap-eight reset](https://github.com/eliottcassidy2000/math/blob/c9891ccb036e47492f7d8337191ec8f3fbc4fa2c/research/hardy-gilbreath-cap-eight-four-fold-binary-reset.md) and the [height-three cutoff for one gap ten](https://github.com/eliottcassidy2000/math/blob/951bce5660171da76aa7940947d67dc6ba0af098/research/littlewood-gilbreath-one-gap-ten-thirteen-depth-fence.md). Take any consecutive prime window above 19 in which every raw gap is at most eight except for gaps of ten, with at most one ten in each run of nineteen raw gaps. Then **row 18 of the iterated absolute half-gap differences is binary**, and all later rows are exactly the staggered Rule 90 update. This supplies a local integer reset, not just a bound on height three.

## Exact certificate

Every depth-18 cell has a cone of nineteen raw gaps. If it has no ten, apply the cap-eight theorem. Otherwise enumerate nineteen-symbol half-gap words over {1,2,3,4,5} with exactly one 5. Prune a prefix if its vertex prefix sums (including 0) cover every residue modulo any of 3,5,7,11,13,17,19. Multiplying these sums by two does not affect the test. A covered residue set forbids a translation whose primes are all above 19. The surviving word's exact apex is computed by appending to the right edge: if the old diagonal is x and the new half-gap is a, the new diagonal starts with y[0]=a and has y[j]=|x[j−1]−y[j−1]|. Thus every surviving word is tested without computing signed lifts.

At depth 17 there are 68,318 one-ten words surviving the wheel, with precisely two nonbinary apices, both 2. At depth 18 there are 71,090 surviving words and **zero** nonbinary apices. The two depth-17 words are reversals. One is:

    1 2 1 5 4 3 2 3 3 4 3 3 2 3 4 3 3 2

The total ordinary span is 102. In the displayed orientation the starting residues 1,2,1,4,6,1,1,5 modulo 2,3,5,7,11,13,17,19 respectively avoid zero on all nineteen marked prime vertices. Larger primes cannot be covered by nineteen vertices. To force consecutiveness conditionally, assign a different fresh prime above 102 to each of the 33 even offsets strictly inside the span not used as marked vertices. Require that skipped site to be divisible by its assigned prime and use the displayed small-prime residues. The CRT progression then has nineteen admissible affine forms, and each skipped odd candidate in the resulting interval is composite for sufficiently large starts. Dickson's conjecture would therefore make depth 18 sharp for actual consecutive primes. It is unconditionally sharp for the admissible-word model.

An unconditional consecutive-prime depth-11 witness starts at 1,225,061 and ends at 1,225,127; its apex is 2. This shows an isolated gap of ten can obstruct the binary reset well after depth four, but does not claim that the two depth-17 words have an actual prime realization.

## Standalone exact wheel replay

```js
const P=[3,5,7,11,13,17,19], D=19;
const W=Array.from({length:D+1},()=>new Uint32Array(P.length).fill(1));
const T=Array.from({length:D+1},()=>new Uint8Array(D+1));
const live=new Uint32Array(D), bad=new Uint32Array(D), raw=[];
const survivors=[];
function walk(d,z,used){
 for(let a=1;a<=(used?4:5);a++){
  let ok=true;
  for(let j=0;j<P.length;j++){
   const p=P[j], v=W[d][j]|(1<<((z+a)%p));
   if(v===(1<<p)-1){ok=false;break}
   W[d+1][j]=v;
  }
  if(!ok)continue;
  const x=T[d],y=T[d+1],h=used||a===5;
  raw[d]=a;y[0]=a;
  for(let j=1;j<=d;j++)y[j]=Math.abs(x[j-1]-y[j-1]);
  if(h){
   live[d]++;
   if(y[d]>1){bad[d]++;if(d===17)survivors.push(raw.slice(0,d+1));}
  }
  if(d+1<D)walk(d+1,z+a,h);
 }
}
walk(0,0,false);
if(live[17]!==68318||live[18]!==71090||bad[17]!==2||bad[18]!==0)
 throw Error("wheel replay mismatch");
console.log(survivors);
```

The adjacent absolute difference of two binary entries is their XOR. Hence the certificate propagates to every available later row of the same window. No conclusion is made at prime 2, for clustered or larger gaps, or for the fixed Rule 30 center.
