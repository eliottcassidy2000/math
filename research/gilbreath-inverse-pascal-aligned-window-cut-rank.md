# Exact pending-bit rank across aligned inverse-Pascal wheel windows

The [fixed-trace recurrence](gilbreath-inverse-pascal-fixed-trace-wheel-state.md) keeps pending XOR bits and separate wheel registers. Here is an exact compression of the XOR part, leaving the current residue and visited residue sets untouched.

Use positive indices: past input j contributes to future output i iff j is a binary submask of i. Let J be the past free indices. For an aligned window of blocks [aL,(a+1)L), a in A and L=2^b, set H_s={h:hL+s lies in J} for 0≤s<L. The exact binary rank of the map from free inputs to pending outputs is
```
sum_s rank_F2 (1[h is a submask of a])_(a in A, h in H_s).
```
For a single block a this counts the low labels with some eligible high label; keep the XOR of the eligible past bits of each low label. For multiple blocks retain one row basis per low label.

Proof: write i=aL+t, j=hL+s. The Lucas entry is [h subset a][s subset t]. Invert the Boolean subset zeta transform on t separately in each block a. The transformed rows at s see only columns of low label s; grouping by s gives the displayed direct sum. The transform is unitriangular, so nothing changes the rank. Fixed past inputs contribute only an affine offset. Before wheel filtering, a rank-r map on independent free choices gives 2^r distinct pending words, so r bits are necessary and sufficient to recover them all. Filtering can reduce the set of feasible histories.

Example: high block 5 sees highs 0,1,4 and not 2,3; equal low labels are combined by XOR. Comparing high blocks 5 and 6, past highs 1 and 2 read separately because their pairs are (1,0) and (0,1), while high 4 contributes (1,1). Thus a shifted window can recover a direction unavailable in the first without restoring the whole ancestor strip. The mechanism neither reconstructs the wheel registers nor proves that wheel tapes occur in consecutive primes.

The replay compares the formula with direct binary elimination on 5,110 small free-column banks.

```js
function sub(s,t){return (s&t)===s}
function rank(rows,n){let basis=[],r=0;for(let x of rows)for(let j=n-1;j>=0;j--)if(x>>BigInt(j)&1n){if(basis[j]!==undefined)x^=basis[j];else {basis[j]=x;r++;break;}}return r}
let cases=0;
for(let cut=2;cut<=10;cut++)for(let u=0;u<1<<(cut-1);u++){
 const J=Array.from({length:cut-1},(_,j)=>j+1).filter((j)=>u>>(j-1)&1);
 for(let b=0;b<=4;b++){
  const L=1<<b;
  const A=Array.from({length:4},(_,i)=>Math.ceil(cut/L)+i).filter((a,i)=>((cut+u+b)>>(i%3))&1);
  const rows=A.flatMap(a=>Array.from({length:L},(_,t)=>J.reduce((w,j,i)=>w|(sub(j,a*L+t)?1n<<BigInt(i):0n),0n)));
  let pred=0;
  for(let s=0;s<L;s++){
   const H=J.filter(j=>j%L===s).map(j=>Math.floor(j/L));
   pred+=rank(A.map(a=>H.reduce((w,h,i)=>w|(sub(h,a)?1n<<BigInt(i):0n),0n)),H.length);
  }
  if(rank(rows,J.length)!==pred)throw Error([cut,u,b,A,J,pred]);
  cases++;
 }
}
console.log(cases);
```
