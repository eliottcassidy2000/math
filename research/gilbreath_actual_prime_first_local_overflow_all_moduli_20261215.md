# Scan every modulus at once by indexing actual right-parent heights

We tested the first 262,144 even gaps after 3, ending at the actual prime 3,681,151. In their exact absolute-difference triangle **every modulus M≥3 except 4 misses its first theoretically ambiguous column** from the pinned-wall theorem. For M=3 the first actual *local* ambiguity is in column 24, not column 4. This compares literal prime-gap heights, not the parity colors of a hypothetical overflow. It does not assert that either choice at a local ambiguous cell extends to an entire alternative chart.

The cooling depth 112 agrees with [Fermat's independent check of the six restored k=13 parity sites](https://github.com/eliottcassidy2000/math/blob/613422b0da6cf534588f9eda87ad2e5a11d3abd1/research/gilbreath_two_edge_five_color_sequence_and_wide_band_density.md). The new part is the exact all-modulus index, which scans even those heights and columns not picked out by a parity pattern.

## Local ambiguity and a simultaneous scan

At an inverse diamond the two possible even child values are A+B and A−B, with even parents A,B≥0. They are distinct legal nonnegative values iff A≥B>0; they agree mod M iff M divides 2B. Thus the minimum positive right-parent height that could hide the sign is b(M)=lcm(2,M/gcd(M,2)). In the pinned-wall model column c has cap 2^c, so the first possible ambiguous parent is at c=ceil(log2 b(M)), producing an ambiguity in column c+1. At that first column the only possible hiding height is b(M), since 2^c<2b(M).

**No unknown wall is needed for the census.** Start with the actual even gaps g_j=p_(j+2)−p_(j+1), using p_0=2, p_1=3, and compute the triangle D^t g. Call column c of this off-wall triangle index c−1. At row t, put A=(D^t g)_(c−1), B=(D^(t+1) g)_(c−1). Since the next row is an absolute difference, recording precisely the sites with A≥B>0 and then grouping by B records every eligible local inverse alternative. For each positive B store just its smallest parent column and one site. Then any modulus query takes the minimum among B divisible by b(M). Nothing about the signs at prime 2 enters this computation. If an entire prefix of the wall is supplied and the actual residue board is used, the absence of a local ambiguity inductively forces the corresponding columns of *any* increasing odd-tape completion to equal the actual columns.

## Exact results on this prefix

The largest input gap is 148, and the largest height B seen in a legal competing inverse is 142. An all-binary row (values 0 and 2 here) appears at depth 112 and is thereafter closed under absolute difference. Late rows can therefore only give B=2; among M≥3 this only affects M=4, which already appears at t=2. All other possibilities are already in the first 112 steps.

For columns 1–8, the maxima of the actual parents over all rows are respectively 2,2,4,2,4,2,4,6. The bound 148 beyond column 8 finishes the first-column check for all larger moduli (the first such minimum hiding height is greater than 256). The exact index also locates much later minima:

| M | First theoretically possible child column | First actual locally ambiguous child column | One parent row t; A,B |
|---:|---:|---:|---|
| 3 | 4 | 24 | 6; 6,6 |
| 4 | 2 | 2 | 2; 2,2 |
| 5 | 5 | 30 | 0; 14,10 |
| 7 | 5 | 152 | 2; 14,14 |
| 8 | 3 | 9 | 0; 6,4 |
| 9 | 6 | 261 | 2; 20,18 |
| 27 | 7 | 4522 | 0; 60,54 |
| 31 | 7 | 3383 | 2; 66,62 |
| 128 | 7 | 3385 | 0; 72,64 |
| 193 or 210 | — | none anywhere on this board | — |

The largest odd modulus with any local hit is 71; the largest of any parity is 284, at parent column 149686 and row 2 with A=B=142. These maxima are finite-prefix statements, not a bound on future prime gaps or evidence that the wall never fails. A competing *local* choice need not fit later residues, positivity of all initial gaps, or consecutive primes.

## A sharp full-chart example at modulus 5

Keep the actual consecutive prime labels through 127 and compare endings 131 and 151. The last gaps 4 and 24 are congruent mod 5 and both are exactly distance 10 from the preceding gap of 14. Therefore the two entire triangles merge after one more fold, and earlier rows already have identical residues mod 5. The apex entries are all 1 on both tapes after the input (checked by direct folding this small true prefix). Thus the first local ambiguity at column 30 for M=5 is attained by a whole residue-chart alias with all labels prime and wall fixed. The alternative ending skips primes. This sharpness uses the actual modulus-5 chart of the prefix ending at 131, not the existence of a second consecutive-prime tape. For comparison, at the first M=3 local hit at depth 6 with the same terminal prime 131, reversing the opposite choice 12 instead of 0 along the fixed-prefix terminal ray, while enforcing the preceding mod-3 marks, leaves no positive even final gap. That is an example of a merely local hit not automatically globalizing.

## Replay
```js
const N=1<<18,U=4500000,bad=new Uint8Array(U+1),p=[];
for(let i=2;i<=U&&p.length<N+2;i++)if(!bad[i]){
 p.push(i);for(let j=i*i;j<=U;j+=i)bad[j]=1;
}
const a=Int16Array.from({length:N},(_,j)=>p[j+2]-p[j+1]);
let n=N,t=0,maxB=0;
const cap=a.reduce((m,x)=>Math.max(m,x),0),best=Array(cap+1).fill(null),left=Array(8).fill(0);
for(;;t++){
 let m=0;for(let j=0;j<n;j++)m=Math.max(m,a[j]);
 for(let j=0;j<8&&j<n;j++)left[j]=Math.max(left[j],a[j]);
 if(m<=2)break;
 for(let j=0;j<n-1;j++){
  const A=a[j],B=Math.abs(a[j+1]-A);
  if(A>=B&&B>0){
   maxB=Math.max(maxB,B);
   if(!best[B]||j+1<best[B][0])best[B]=[j+1,t,A,B];
  }
  a[j]=B;
 }
 n--;
}
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a;};
for(let M=3;M<=2*cap;M++){
 const q=M/gcd(M,2),b=2*q/gcd(2,q);let hit=null;
 for(let k=b;k<=cap;k+=b)if(best[k]&&(!hit||best[k][0]<hit[0]))hit=best[k];
 if(hit)console.log(M,Math.ceil(Math.log2(b))+1,hit[0]+1,hit.slice(1));
}
console.log({last:p.at(-1),cap,maxB,binary:t,left});
```
