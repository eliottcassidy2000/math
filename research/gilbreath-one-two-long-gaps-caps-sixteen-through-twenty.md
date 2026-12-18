# Cooling prime-gap blocks with one or two gaps as large as twenty

Extend the [bounded-gap admissibility thresholds](https://github.com/eliottcassidy2000/abstract-structures/blob/8adfd61b83dc54e264cd5baee07f0570217391ce/abstract-concepts/gilbreath-two-long-gaps-and-unbounded-separated-gap-cutoffs.md) and [finite prime exclusion](https://github.com/eliottcassidy2000/abstract-structures/blob/bf556cd392c985507439d61ec9778f50bdb1a7d7/abstract-concepts/gilbreath-two-gap-terminal-prime-exclusion-through-quadrillion.md) beyond maximum ordinary gap 14. All gaps except one or two are at most eight. Binary depth refers to the absolute-difference triangle of the half-gaps.

| Largest allowed ordinary gap | Exceptions | Sharp admissible binary depth | Verified binary depth for prime blocks through 10^15 |
|---:|---:|---:|---:|
| 16 | 1 | 26 | ≤24 |
| 18 | 1 | 26 | ≤24 |
| 20 | 1 | 30 | ≤28 |
| 16 | 2 | 34 | ≤32 |
| 18 | 2 | 38 | ≤36 |

A width w has w half-gaps and an apex at depth w−1. For the last hot width of the admissible model, the numbers of surviving words up to reversal are respectively 2,7,2,1,2. For the actual-prime exclusion the widths used are 25,25,29,33,37. The counts of translations above 127 surviving the initial wheel through 37 are 8,150,107; 75,033,088; 1,448,883; 550,629; 169,795. The counts after the wheel through 127 are respectively 1,736; 16,185; 58; 5; **0**. The remaining candidates all contain a required prime failing the base-two strong probable-prime condition. The widest gap-18 two-exception case thus needs only its wheel, not exponentiation. The small starts ≤127 are separately checked against the actual consecutive primes, including cases where a wheel prime equals a required site.

## Complete search logic

The candidate state is a full half-gap word up to reversal rather than a word plus a wheel phase. For each odd prime p no greater than the number of sites, check that the partial sums of half-gaps do not exhaust the p residues. Multiplying by two does not change exhaustion; for odd starts the prime 2 imposes no extra obstruction. This condition is equivalent to existence of a starting class in every prime simultaneously by CRT. No larger prime can be exhausted. Reversal transforms a partial-sum set by reflection and translation, so the test is unaffected. Every hot apex has a hot parent and side conditions are inherited by subwords; extending each hot word on both ends proves completeness up to the first empty width and propagates emptiness upward.

The finite primality obstruction reinstates both orientations and all individual starting classes by CRT through 37, then uses the larger wheels and the strong compositeness checks. We never infer primality from passing one base. For prime windows starting above 127, all primes used in the earlier admissibility search are strictly smaller than every site, so rejection by that search is valid. These are only bounded-gap results and do not decide the unrestricted Gilbreath wall.

## Replay

```js
function solve(c,k,target,H=80){
 const primes=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83];
 function admissible(a){for(const p of primes){if(p>a.length+1)break;let r=0,s=1n;for(const h of a){r=(r+h)%p;s|=1n<<BigInt(r);}if(s===(1n<<BigInt(p))-1n)return false;}return true;}
 let row=null; let f=Array.from({length:c-1},(_,i)=>[i+2]).filter(a=>admissible(a));
 for(let n=2;n<=H;n++){const g=new Map,seen=new Set;
  function add(a){let s=String.fromCharCode(...a),t=String.fromCharCode(...a.slice().reverse());if(t<s){s=t;a.reverse()}if(seen.has(s))return;seen.add(s);if(!admissible(a))return;
   const b=a.slice();for(let j=n-1;j>0;j--)for(let i=0;i<j;i++)b[i]=Math.abs(b[i]-b[i+1]);
   if(b[0]>1)g.set(s,a);
  }
  for(const a of f)for(let h=1,B=a.filter(x=>x>4).length>=k?4:c;h<=B;h++){add([h,...a]);add([...a,h])}
  if(n===target)row=[...g.values()]; if(!g.size)return [n-1,f,row];
  f=[...g.values()];
 }throw Error('no cutoff');
}
function exclude(words,X){
 let counts=[0,0],extra=0;const cp=[41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127];
 for(const base of words)for(const word of [base,base.slice().reverse()].filter((w,i)=>!i||w.join()!=base.join())){
  let O=[0];for(const x of word)O.push(O.at(-1)+2*x);
  function R(p){const a=new Uint8Array(p).fill(1);for(const o of O)a[(p-o%p)%p]=0;return a}
  let M=2,F=[1];for(const p of [3,5,7,11,13,17,19,23,29,31,37]){let g=[],g0=R(p);for(const a of F)for(let j=0;j<p;j++){const x=a+j*M;if(g0[x%p])g.push(x);}F=g;M*=p;}
  const gs=cp.map(R);
  for(const a of F)for(let x=a;x+O.at(-1)<=X;x+=M){if(x<=127)continue;counts[0]++;
   if(gs.some((g,i)=>!g[x%cp[i]]))continue;counts[1]++;
   if(O.every(o=>probable(x+o)))extra++;
  }
  for(let x=3;x<=127;x+=2)if(O.every(o=>prime(x+o)))extra++;
 }
 return [counts,extra];
}
function prime(y){if(y<2)return false;for(let d=2;d*d<=y;d++)if(y%d===0)return false;return true}
function probable(y){const N=BigInt(y);let d=N-1n,k=0;while(!(d&1n)){d>>=1n;k++;}
 let a=2n,b=1n;while(d){if(d&1n)b=b*a%N;a=a*a%N;d>>=1n;}if(b===1n||b===N-1n)return true;
 for(let j=1;j<k;j++){b=b*b%N;if(b===N-1n)return true;}return false;
}
for(const [c,k,w] of [[8,1,25],[9,1,25],[10,1,29],[8,2,33],[9,2,37]]){
 const [d,terminal,row]=solve(c,k,w);
 console.log(2*c,k,d,terminal.length,w,row.length,exclude(row,10**15));
}
const P=[];for(let i=3;i<4000;i+=2)if(prime(i))P.push(i);
for(const [c,k,w] of [[8,1,25],[9,1,25],[10,1,29],[8,2,33],[9,2,37]])
 for(let i=0;P[i]<=127;i++){
  const a=P.slice(i+1,i+w+1).map((x,j)=>(x-P[i+j])/2);
  if(a.length!==w||Math.max(...a)>c||a.filter(x=>x>4).length>k)continue;
  for(let j=w-1;j>0;j--)for(let h=0;h<j;h++)a[h]=Math.abs(a[h]-a[h+1]);
  if(a[0]>1)throw Error("small start survives");
 }
```
