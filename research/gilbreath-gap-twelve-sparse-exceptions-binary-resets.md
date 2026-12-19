# Allowing sparse gaps of twelve: binary reset depths 23, 26 and 32

Consider a consecutive odd-prime window with all raw gaps at most 12. Call gaps 10 and 12 exceptional. For each row of the table, if every cone of \(d+1\) raw gaps uses at most \(k\) exceptional gaps and the window starts above the indicated prime, the half-gap difference row at depth \(d\) is binary. All deeper rows are then **exactly Pascal XOR**, not just congruent to it. Counting 10 and 12 jointly is essential to the hypothesis: in the last case the witness uses three twelves and no tens.

| Exceptional gaps per tested cone \(k\) | Reset depth \(d\) | Start above | Largest nonbinary bank in the proving sieve | Fully admissible obstructions at depth \(d-1\) |
|---:|---:|---:|---:|---:|
| 1 | 23 | 11 | 252 | 4 |
| 2 | 26 | 13 | 1,390 | 4 |
| 3 | 32 | 13 | 5,532 | 16 |

This extends the [cap-ten cone argument](https://github.com/eliottcassidy2000/abstract-structures/blob/3cc6d6a5f2dc1d9183907a31a9f46efecc93f64d/abstract-concepts/gilbreath-gap-ten-unrestricted-binary-reset-depth46.md) to an alphabet with an extra letter and a joint count of rare marks. The [two-ten depth-24 proof](https://github.com/eliottcassidy2000/math/blob/526f41b68f09fa01a4e28b995b00b871318295f3/research/weil-gilbreath-two-gap-tens-binary-reset-depth-24.md) and [three-ten depth-26 proof](https://github.com/eliottcassidy2000/math/blob/ce39a0a021ab683f7baf39cef9cd1274a17d33f3/research/hadamard-gilbreath-three-gap-tens-depth-26.md) impose the smaller raw cap ten and are consistent with the added cost here.

## Why the reduced search is complete

Take the half-gaps as letters 1 through 6. A nonbinary apex has at least one nonbinary child since two binary child apices always produce 0 or 1. Every subword also inherits the exceptional count cap, and inherits admissibility: translate its marked offsets by the negative of its starting offset. Thus it is enough to begin with the nonbinary one-letter words, append or prepend one letter to every surviving word, deduplicate, and recompute the apex as the absolute difference of the two named child apices. If a child is not in the bank, its exact value is recomputed rather than treating it as a zero. The wheel uses all odd primes through 11 or through 13 as specified. We use prefix sums of *half*-gaps, which have the same admissibility as full gaps modulo odd primes because multiplication by 2 is invertible. Parity itself allows the start to be odd.

One height-two word at each of depths 22, 25 and 31, respectively, is:
```
61212343234333234323432
61212432334324543324323343
12124323343263433632634332342121
```
All pass every prime modulus: the check goes through prime 31 and every larger prime has more residue classes than points. Under Dickson's conjecture all three depths are sharp: choose distinct larger primes to force unmarked offsets composite, by CRT, and apply the admissible-linear-forms assertion to the remaining marked positions. This verifies conditional realizability for consecutiveness, not just for an arbitrary subsequence of primes.

A direct prime scan through 20 million finds height two at depth 11 in each regime and no deeper nonbinary cone with its corresponding exceptional count cap up to the tested maximum of 32 gaps. For \(k=3\), one actual window starts at 659 and ends at 743, with exceptional raw gaps \(12,10,10\). These are interior reset statements, not a proof of the unrestricted prime-2 wall or the Rule 30 prize column.

## Replay

```js
function hot({M=60,maxMarks=Infinity,S=1,which="both",P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59],limit=200000}={}){
 const alph=which==="six"?"12346":"123456";
 const marked=c=>which==="six"?c==="6":c==="5"||c==="6";
 function eligible(w){
  let last=-S,k=0,o=[0];
  for(let i=0;i<w.length;i++){const c=w[i];if(marked(c)){if(i-last<S||++k>maxMarks)return false;last=i;}o.push(o.at(-1)+Number(c));}
  for(const p of P){if(p>o.length)break;if(p<=31){let n=0;for(const a of o)n|=1<<(a%p);if(n===2**p-1)return false;}else{let n=0n;for(const a of o)n|=1n<<BigInt(a%p);if(n===(1n<<BigInt(p))-1n)return false;}}
  return true;
 }
 function val(w){const a=Array.from(w,Number);for(let j=a.length-1;j>0;j--)for(let i=0;i<j;i++)a[i]=Math.abs(a[i]-a[i+1]);return a[0];}
 let A=new Map;
 for(const c of alph)if(c!=="1")A.set(c,+c);
 let out=[];
 for(let m=1;m<=M;m++){
  const h=Array(6).fill(0);for(const x of A.values())h[x-1]++;
  out.push([m,A.size,h,A.size<=24?[...A]:null]);if(!A.size||A.size>limit)break;
  let B=new Map,U=new Set;
  for(const w of A.keys())for(const c of alph)for(const z of [w+c,c+w]){
   if(U.has(z))continue;U.add(z);if(!eligible(z))continue;
   const x=z.slice(0,-1),y=z.slice(1),v=Math.abs((A.get(x)??val(x))-(A.get(y)??val(y)));
   if(v>=2)B.set(z,v);
  }
  A=B;
 }
 return out;
}
const P=[3,5,7,11,13,17,19,23,29,31];
for(const [k,d,p,N,w] of [
 [1,23,11,4,"61212343234333234323432"],
 [2,26,13,4,"61212432334324543324323343"],
 [3,32,13,16,"12124323343263433632634332342121"]
]){
 const a=hot({maxMarks:k,M:d+1,P:P.filter(q=>q<=p)}).at(-1);
 const b=hot({maxMarks:k,M:d,P}).at(-1);
 if(a[0]!==d+1||a[1]||b[0]!==d||b[1]!==N||!b[3].some(([t,v])=>t===w&&v===2))throw Error([k,a,b]);
}
```

Actual-prime cross-check:

```js
const N=20000000,p=new Uint8Array(N+1);
for(let j=2;j*j<=N;j++)if(!p[j])for(let k=j*j;k<=N;k+=j)p[k]=1;
let last=31,w=[],start=[],best=[1,1,1],examples=[];
for(let a=37;a<=N;a+=2)if(!p[a]){
 const b=(a-last)/2;
 if(b>6){w=[];start=[];}
 else{
  w.push(b);start.push(last);
  if(w.length>32){w.shift();start.shift();}
  let marks=0;
  for(let i=w.length-1;i>=0;i--){
   if(w[i]>=5)marks++;if(marks>3)break;
   let m=w.length-i;
   if(m<=Math.min(...best.slice(Math.max(0,marks-1))))continue;
   const f=w.slice(i);for(let n=f.length-1;n>0;n--)for(let j=0;j<n;j++)f[j]=Math.abs(f[j+1]-f[j]);
   if(f[0]>1)for(let k=Math.max(0,marks-1);k<3;k++)if(m>best[k]){
    best[k]=m;examples[k]=[start[i],a,w.slice(i),f[0]];
   }
  }
 }
 last=a;
}
console.log(best,examples);
```
