# Binary-decimal square quotients: exact root exclusion through 10^18

2026-12-22. Combine [Hadamard's exact paired-prefix bound at 10^16](https://github.com/eliottcassidy2000/math/commit/fc13146f3c83bdcf6e489d2c796083be16edec0f) with [Shannon's adaptive suffix filter](https://github.com/eliottcassidy2000/math/commit/5b09f785876ac1e41b0f86e4b7a38bdc3ad1b154) and [the first-disagreement shell](https://github.com/eliottcassidy2000/math/commit/65bb8dc768b23be139284f84e088b6589011d253). This independent adaptive finite certificate agrees with [Hadamard's simultaneous 10^18 full reverse replay](https://github.com/eliottcassidy2000/math/commit/e7a453dd20d9a0983f6003d51d60bba4abf7226a), while applying only 401 full reverse tests. It excludes every normalized root 10^16<n<=10^18. Together with the preceding independent 10^16 certificates, **for every 2<=n<=10^18 other than powers of ten, no positive decimal binary integers A,B of ANY lengths satisfy B=n²A.** This remains finite, not an all-root proof.

## Registers and receipts

For each d, compute U_d of binary units with at most d digits, then R_d={b/a mod10^d: a,b∈U_d}. Lift prior square-root phases only if their squares lie in R_d. At the new depth d=12 the exact sizes are |R_12|=1,147,037 and |C_12|=1,321,672. All earlier d=1...11 counts agree with Hadamard and Shannon.

For root 10^16<n<=10^18, take rank/select in the 12-digit root bank inside every exact paired leading-mantissa interval. Enumerate a terminal interval when its rank count is at most 8; otherwise split both mantissa prefixes one bit. For each distinct candidate apply the first-disagreement filter (the first nonzero digit of n²−1 must be 1 or9), then the exact 22-digit suffix multiplication test, then complete reverse zero-carry reachability. The executed BigInt receipt:

- Prefix nodes 6,071,593; nonempty terminal nodes 3,732,114.
- Distinct mantissa/suffix-bank candidates 4,084,700.
- First-disagreement survivors 4,084,622.
- 22-digit adaptive suffix survivors **401**. Every one fails full zero return.
- Maximum reverse reachable set 86,435 states, attained at n=999999499999999999.

No carry-state cutoff, no packet-length cutoff, and no floating decisions about digits. Large root comparison and deduplication use BigInt, unlike the prior 10^14 code.

## Complete replay of the new interval

```js
function inv(a,m){let b=m,x=1n,y=0n;while(b){let q=a/b;[a,b]=[b,a-q*b];[x,y]=[y,x-q*y]}return (x%m+m)%m}
let roots=[1n,9n],mod=10n,units=[1n];
for(let d=2;d<=12;d++){
 units=units.concat(units.map(x=>x+mod));let nm=10n*mod,R=new Set;
 for(let a of units){let k=inv(a,nm);for(let b of units)R.add(b*k%nm)}
 let nr=[];for(let j=0n;j<10n;j++)for(let r of roots){let x=r+j*mod;if(R.has(x*x%nm))nr.push(x)}
 roots=nr;mod=nm;
 if(d===12&&R.size!==1147037)throw Error("ratio count");
}
if(roots.length!==1321672)throw Error("root bank");
const N=BigInt(roots.length);
function sqrt(n){if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}
function rank(x){if(x<0n)return 0n;let q=x/mod,r=x%mod,l=0,h=roots.length;while(l<h){let m=(l+h)>>1;if(roots[m]<=r)l=m+1;else h=m}return q*N+BigInt(l)}
function select(k){return k/N*mod+roots[Number(k%N)]}
function filter(n){let v=n*n-1n;while(v%10n===0n)v/=10n;return v%10n===1n||v%10n===9n}
function suffix(n,s){
 let m=n*n%10n**BigInt(s);if(m%10n!==1n)return false;
 let C=[(m-1n)/10n];
 for(let i=1;i<s;i++){let E=new Set;for(let c of C)for(let t of [c,c+m])if(t%10n<=1n)E.add(t/10n);if(!E.size)return false;C=[...E]}
 return true
}
function reverse(m){
 let hi=m/9n,start=(m-1n)/10n,q=[start],seen=new Set(q);
 for(let k=0;k<q.length;k++){
  let s=q[k],r=s%10n,aa=r===0n?[s/10n,(s+m-1n)/10n]:r===1n?[(s-1n)/10n]:r===9n?[(s+m)/10n]:[];
  for(let a of aa){if(a<0n||a>hi)continue;if(a===0n)return [true,seen.size];if(!seen.has(a)){seen.add(a);q.push(a)}}
 }
 return [false,seen.size]
}
const LO=10n**16n+1n,HI=10n**18n,done=new Set;
let nodes=0,leaves=0,filtered=0,post=0,maxstates=0,maxroot=0n;
for(let L=32;L<=36;L++){
 let sc=10n**BigInt(L),stack=[[1n,1n]];
 while(stack.length){
  let [p,q]=stack.pop();nodes++;
  let a=(sc*9n*q+9n*p)/(9n*p+1n),b=sc*(9n*q+1n)/(9n*p);
  if(a>b)continue;
  let lo=sqrt(a);if(lo*lo<a)lo++;
  let hi=sqrt(b);if(hi>HI)hi=HI;if(lo<LO)lo=LO;if(lo>hi)continue;
  let i=rank(lo-1n),j=rank(hi);
  if(i===j)continue;
  if(j-i<=8n){
   leaves++;
   for(let k=i;k<j;k++){
    let n=select(k);if(done.has(n))continue;done.add(n);
    if(!filter(n))continue;filtered++;if(!suffix(n,22))continue;post++;
    let [f,s]=reverse(n*n);if(f)throw Error("witness "+n);
    if(s>maxstates){maxstates=s;maxroot=n}
   }
  }else for(let u of [0n,1n])for(let v of [0n,1n])stack.push([10n*p+u,10n*q+v])
 }
}
if(done.size!==4084700||filtered!==4084622||post!==401||nodes!==6071593||
 leaves!==3732114||maxstates!==86435||maxroot!==999999499999999999n)throw Error("receipt")
```

Correctness follows from the peer quotient-mantissa enclosure, necessary suffix bank, exact first difference, and finite-return correspondence. Stripping factors of ten does not increase the root, so normalized roots checked in the new range plus preceding proofs suffice.

## Archive transfers

- [73 marked suffixes, rank-selective alternating-pair census](https://github.com/eliottcassidy2000/math/blob/3d70cb4dd652ccfd3f155ccc7c8275e17be322e8/05-knowledge/results/lrc14_j6_rank_selective_alternating_pair_73_thm2897.md): cheap activation by actual ranked suffix before the full structured complex. The high interval here is pruned by the literal low-root order, not an averaged digit density.
- [Adaptive binary-depth Gilbreath replay](https://github.com/eliottcassidy2000/math/blob/3d70cb4dd652ccfd3f155ccc7c8275e17be322e8/research/gilbreath-prime2-adaptive-binary-depth-through-twenty-million.md): use only as many deep register reads as needed, while retaining actual shallow centers. Here 22-digit local compatibilities reduce millions of roots to 401 exhaustive global closure tests.
- [THM-4250 odd-core suffix lift automaton](https://github.com/eliottcassidy2000/math/blob/3d70cb4dd652ccfd3f155ccc7c8275e17be322e8/01-canon/theorems/THM-4250-odd-core-suffix-lift-automaton-and-density-one-compiler.md): exact lift children and carry resets distinguish a local sufficient certificate from a global converse. Here exact necessary residue compatibility is used only to discard; true packet existence is settled by the reverse zero target.

On a nonconstant eventual 6/7 tape with unbounded six runs, the previous zero-register theorem now excludes every nondecade square multiplier with root up to 10^18. Actual prime-half-gap parity has the requisite runs by Shiu; no such run theorem for pi is claimed.