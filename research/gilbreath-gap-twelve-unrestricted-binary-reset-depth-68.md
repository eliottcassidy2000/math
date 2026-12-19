# Raw prime gaps at most twelve give an unrestricted binary reset at row 68

For a consecutive prime window starting **above 67** with every ordinary gap at most 12, the row at depth 68 of iterated absolute differences of the half-gaps is binary. Every deeper row is then exactly Pascal XOR. There is no restriction on the placement or frequency of tens and twelves. This extends [Littlewood's height cutoffs](https://github.com/eliottcassidy2000/math/blob/42bb0c9d2dc3e2883ccfc9d0d05509db63a4cdbf/research/littlewood-gilbreath-cap-twelve-height-cutoffs-28-51.md) from a cap of two to a binary reset, and [Lagrange's sparse three-exception result](https://github.com/eliottcassidy2000/math/blob/3da0a03e0a048af4c30b877a0619643bffdfdefd/research/gilbreath-gap-twelve-sparse-exceptions-binary-resets.md) to larger counts.

With an additional cap on the number of tens and twelves in each tested cone, the new exact wheel results are:

| Per-cone exception cap | Binary row | Start above | Oriented obstruction words at previous row |
|---:|---:|---:|---:|
| 4 | 36 | 37 | 2 |
| 5 | 38 | 37 | 4 |
| 6 | 38 | 37 | 8 |
| None | 68 | 67 | 1,008 |

The preceding unrestricted row has 504 reversal pairs, all with apex 2. Each passes every prime-modulus test: its 69 marked positions were checked at every odd prime up to 67, and larger primes have more classes than positions. For any such template, use one distinct sufficiently large prime for each interloper and choose a single residue class by CRT, killing the interlopers without killing the marked forms. Dickson's conjecture would then realize the whole consecutive-prime word at arbitrarily large starts. Thus the table is sharp **under Dickson**, not a claim that a depth-67 consecutive-prime example is known.

## Reduced search and certification

A nonbinary parent has at least one nonbinary child. Generate extensions on both ends of every marked child in the bank. On an eligible word, a missing child from the bank is binary, so its exact value is the Lucas parity of its top row. This avoids redoing the whole triangle; eligibility is inherited by both children. Absolute-difference apices are unchanged by reversal, so store just one orientation. There is no nonbinary palindromic word at length ≥2: every fold preserves reflection and the last pair is equal. Therefore oriented counts are twice bank sizes at these lengths.

Test the odd-prime wheel on the marked prefix sums of half-gaps; multiplying by two does not affect which classes are occupied. From an already admissible child, an extension covers a modulus only if the old prefix sums missed exactly one residue. When appending, check whether the new total is that residue; when prepending letter c, the old sums shift by c, so check whether the old missing residue is −c. This is the same full wheel test, with a cheaper extension operator. The unrestricted canonical bank peaks at 324,596 reversal pairs at length 31. It has 504 at length 68 and is empty at length 69. A slower direct-prefix implementation agrees with every oriented count from length two through twenty-one.

### Exact replay

```js

function go(limit=1600000,M=85,P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79],K=99){
 let A=new Map([["2",2],["3",3],["4",4],["5",5],["6",6]].filter(([w,x])=>x<5||K>=1)),S=[],res=[];
 for(let m=1;m<=M;m++){
  let hist=Array(6).fill(0);for(let x of A.values())hist[x-1]++;res.push([m,A.size,hist,A.size<30?[...A]:m>=67?[A.entries().next().value]:null]);if(!A.size||A.size>limit)break;
  const B=new Map();let picks=[0];for(let j=m-1,b=1;j;j=Math.floor(j/2),b*=2)if(j%2)picks=picks.concat(picks.map(x=>x+b));
  const parity=w=>{let b=0;for(let j of picks)b^=w.charCodeAt(j)&1;return b};
  const rev=w=>{for(let i=0,j=w.length-1;i<j;i++,j--){let d=w.charCodeAt(i)-w.charCodeAt(j);if(d<0)return w;if(d>0)return w.split("").reverse().join("");}return w};
  for(const [w,H] of A){
   let total=0,nk=0;S[0]=0;for(let i=0;i<m;i++){let x=w.charCodeAt(i)-48;total+=x;S[i+1]=total;nk+=+(x>=5);}
   let R=nk>=K?15:63,L=R;
   for(let p of P){
    if(p>m+2)break;
    let need=-1;
    if(p<=31){let u=0;for(let i=0;i<=m;i++)u|=1<<(S[i]%p);let z=(2**p-1)^u;if(z&&(z&(z-1))===0)need=31-Math.clz32(z);}
    else{let u=0n;for(let i=0;i<=m;i++)u|=1n<<BigInt(S[i]%p);let z=((1n<<BigInt(p))-1n)^u;if(z&&(z&(z-1n))===0n)need=z.toString(2).length-1;}
    if(need>=0)for(let c=1;c<=6;c++){if((total+c)%p===need)R&=~(1<<(c-1));if((p-c%p)%p===need)L&=~(1<<(c-1));}
    if(!(L|R))break;
   }
   for(let c=1;c<=6;c++){
    if(R&(1<<(c-1))){let y=w.slice(1)+c, v=Math.abs(H-(A.get(rev(y))??parity(y)));if(v>=2) B.set(rev(w+c),v);}
    if(L&(1<<(c-1))){let y=c+w.slice(0,-1),v=Math.abs(H-(A.get(rev(y))??parity(y)));if(v>=2) B.set(rev(c+w),v);}
   }
  }
  A=B;
 }
 return res;
}

const U=go(), P=[3,5,7,11,13,17,19,23,29,31,37];
for(const [k,m,c] of [[4,37,1],[5,39,2],[6,39,4]]){
 const t=go(1600000,80,P,k);if(t.at(-1)[0]!==m||t.at(-1)[1]||t.at(-2)[1]!==c)throw Error("sparse census");
}
if(U.at(-1)[0]!==69||U.at(-1)[1]||U.at(-2)[1]!==504||Math.max(...U.map(a=>a[1]))!==324596)throw Error("unrestricted census");
console.log(U.at(-2));
```

This assertion applies only to bounded-gap interior windows. It does not address arbitrary large gaps or the prime-2 boundary of Gilbreath's conjecture, and does not imply anything about the Rule 30 prize trace.
