# The sharp first-drop residue clock through a uniform 10,000-step horizon

Take the positive Collatz shortcut T(x)=x/2 for even x and (3x+1)/2 for odd x. Let α=log₃2. [Terras's coefficient stopping time](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/en/acta-arithmetica/all/30/3/101028/a-stopping-time-problem-on-the-positive-integers) is the first j with 3^s<2^j, counting s odd inputs. Compare the first j with T^j(x)<x.

## Exact modulus

Call j active if j=1 or floor(αj)>floor(α(j−1)). Given horizon H≥1, let J be the last active j≤H. The **least eventual residue modulus** for the yes/no actual drop-by-H test is **2^J**. For the coefficient test the same period holds with no exceptional starts. In positive table coordinates M=4x+1, one read M mod Q can decide the eventual answer exactly iff 2^(J+2) divides Q. In particular a bank of odd moduli cannot replace the dyadic clock.

The first coefficient crossing must end with an even step. For j>1 its odd count s satisfies (j−1)α<s<jα, so only active j are possible. At each such j the word of s initial odds and j−s evens crosses exactly there. Parity words are bijective with residues mod 2^j. Flip only the last symbol at active J: the new cylinder shares the residue mod 2^(J−1) but has no first crossing by J, or by H since no further active date intervenes. This also works with even vs odd at J=1. Thus translation by 2^(J−1) is not a symmetry. Any eventual period stabilizes the periodic residue function, so any period not divisible by 2^J would give precisely such a forbidden symmetry. For fixed H the actual decision equals its coefficient version for all sufficiently large x, by the envelope below. A table modulus Q has period Q/gcd(Q,4) in x, which gives the claimed condition.

## Extremal carry gives a uniform infinite-domain audit

Write 2^j T^j(x)=3^s x+C. If the one-based odd addresses are i_1<...<i_s, then C=Σ 3^(s−r)·2^(i_r−1). Before the first crossing, every prefix has at least ceil(αi) odds. Thus i_r≤1+floor((r−1)/α). The choices at these upper bounds are simultaneously feasible (their count through any prefix i<j is ceil(αi)). They attain the exact maximum carry C_j. The envelope guarantees real descent at the crossing whenever x>C_j/(2^j−3^s). Earlier actual drops are impossible because the slope is ≥1 and the carry is nonnegative.

Compute these envelopes in one pass: maintain the carry of the common balanced prefix, and at each active j read that carry before adding the balanced odd symbol that would otherwise occur at j. Through H=10,000, the largest ratio is at j=9,971 and its floor is 2,403,660. Every integer 2≤x≤2,403,660 passes the direct check, whose longest first coefficient crossing is 224. Above that cutoff the envelope guarantees that each first coefficient crossing by H is a genuine drop. Consequently **the first coefficient and actual drop agree through 10,000 steps, for every x>1**, including the first address when one is attained. This does not assert that every x has a first drop.

```js
const H=10000, ceil=new Uint16Array(H+1);
let z=1n,p=1n,c=0n,s=0,S=0n,D=1n,record=0;
for(let j=1;j<=H;j++){
 const P=2n*p;
 if(P>z){
   const d=P-z;if(c*D>S*d){S=c;D=d;record=j;}
   c=3n*c+p;z*=3n;s++;
 }
 ceil[j]=s;p=P;
}
const lim=Number(S/D);
if(record!==9971||lim!==2403660)throw Error("envelope");
let max=0,arg=0,maxHeight=0;
for(let x=2;x<=lim;x++){
 let y=x,h=0,t=0;
 for(let j=1;j<=H;j++){
   if(y%2){if(!Number.isSafeInteger(3*y+1))throw Error("range");h++;y=(3*y+1)/2;}else y/=2;
   maxHeight=Math.max(maxHeight,y);
   if(h<ceil[j]){if(y>=x)throw Error("delay");t=j;break;}
 }
 if(!t)throw Error("unclosed small input");
 if(t>max){max=t;arg=x;}
}
if(max!==224||arg!==1126015||maxHeight!==78457189112)throw Error("replay");
```

Archive lenses: [marked first-hit versus later meeting](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/first-drop-first-join-ferrers-frontiers.md); [signed table products and carry](https://github.com/eliottcassidy2000/math/blob/6ea08b352fbc58bff19fb41dc7b2075c5b470c40/research/collatz-two-sided-odd-tables-one-bit-seam-eighth-density.md); and the [ballot bound](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-first-crossing-ballot-logarithmic-occupancy.md), which counts the entire family of prefixes rather than its late-odd maximum.
