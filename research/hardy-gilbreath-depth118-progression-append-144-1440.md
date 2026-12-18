# Exactly four or six progression appends on the depth-118 tape

The [minimal missing-residue register](https://github.com/eliottcassidy2000/math/blob/a65db81606d27a7db93c9db559bc5d60587ef3bd/research/gilbreath-launch-minimal-missing-residue-register.md) gives an exact progression test, separate from the grammar of a legal inverse launch.

For any finite admissible old tape A, and progression of new marks x,x+D,...,x+(h−1)D with fixed D>0, there exist admissible starting values x arbitrarily far to the right exactly when **every prime p≤h divides D**. In particular the largest h is the smallest prime not dividing D, minus one. This is an admissibility result, not an assertion of prime values at the marks.

For necessity, if p≤h and p does not divide D, the new marks alone hit all p residues. Conversely, for each prime p≤|A|+h choose one residue missing in A. If p divides D it rules out just one starting residue; otherwise p>h and avoiding the chosen missing residue rules out at most h starting residues. Choose one good start per prime and combine by CRT. Larger primes cannot be filled by that many marks. An arbitrarily large representative ensures no overlap with the old tape.

For the full density rather than existence, let M_p be the complete missing set. The forbidden starts modulo p are exactly
```
F_p(D,h) = intersection_(m in M_p) {m−iD : 0≤i<h}.
```
The density of admissible integer starts is the product of (p−|F_p|)/p for p≤|A|+h. Inactive sets |M_p|>h contribute 1. This uses the actual missing-set geometry, not just its size: changing a unit step can rotate a single exclusion but can change the *number* of forbidden phases when there are two or more missing residues.

## The 144 / 1440 test on the exact depth-118 tape

| Step D | New marks h | Admissible start density | Least start shift above rightmost old mark |
| ---: | ---: | ---: | ---: |
| 144 | 4 | 637875/143064163 | 32 |
| 144 | 5 | 0 | none |
| 1440 | 4 | 72900/3866599 | 36 |
| 1440 | 6 | 100/51243 | 36 |
| 1440 | 7 | 0 | none |
| 6 | 4 | 18225/3866599 | 14 |
| 30 | 6 | 100/51243 | 306 |

For the same four-append query, changing 144 to 1440 multiplies the density by exactly **148/35**. The prime 5 supplies a factor four because it now divides the step. There is also an independent factor 37/35: the two missing residues at 37 rule out two starts at step 144 but no starts at step 1440. Thus the extra dyadic scale is not what changes the maximal length, and shared divisibility data do not by themselves determine the detailed density. The old [144-wrap Petersen receipt](https://github.com/eliottcassidy2000/math/blob/e80bae02d406cef5f7f00f7dad8a73a6bc38c769/research/collatz-petersen-quarter-phase-144-wrap-sixteen-raw.md) and the [1440 hidden tournament slot](https://github.com/eliottcassidy2000/math/blob/e80bae02d406cef5f7f00f7dad8a73a6bc38c769/05-knowledge/results/prime_quotient_collatz_branch_code_20261201/README.md) are separate arithmetic examples of the same read-versus-register distinction. The progressions here do not have to retain the minimum-fragmentation inverse tape or consist of prime labels.

## Replay

```js
const vals=(d,w,F)=>{let H=(1n<<BigInt(d))+1n,D=0n,x=0n,L=[2n*H,x];for(let i=0;i<w.length;i++){let p=d-1-i,z=1n<<BigInt(p);H+=BigInt(w[i]==="1"?1:-1)*(z+D);if(H<=0n)throw Error();x-=2n*H;L.push(x);if(F.includes(p))D+=z;}return L;};
const w="10000010000111101010010100110101011011010110110110101011010001001110011010110010000010011010101001101110110010000010";
const A=vals(118,"0"+w,[108,107,89,88,68,67,51,49,48,47,44,43,41,2]),right=A[0];
const prime=x=>{for(let d=2;d*d<=x;d++)if(x%d===0)return false;return x>1;};
function test(D,h,origin=right){
 const details=[];let a=1n,b=1n;
 const gcd=(x,y)=>y?gcd(y,x%y):x;
 for(let p=2;p<=A.length+h;p++)if(prime(p)){
  const occ=new Set(A.map(x=>Number((x%BigInt(p)+BigInt(p))%BigInt(p))));
  const miss=Array.from({length:p},(_,i)=>i).filter(i=>!occ.has(i));
  if(!miss.length)throw Error(p);
  if(miss.length>h)continue;
  const bad=[];
  for(let x=0;x<p;x++){const o=new Set(Array.from({length:h},(_,i)=>(x+i*(D%p))%p));if(miss.every(v=>o.has(v)))bad.push(x);}
  if(bad.length)details.push([p,miss,bad]);
  a*=BigInt(p-bad.length);b*=BigInt(p);
 }
 const g=gcd(a,b);let next=null;
 if(a){for(let n=1;n<=10000000;n++){if(details.every(([p,,bad])=>!bad.includes((Number(origin%BigInt(p))+n)%p))){next=n;break;}}}
 return {D,h,details,num:String(a/g),den:String(b/g),next};
}
const got=[[144,4],[144,5],[1440,4],[1440,6],[1440,7],[6,4],[30,6]].map(([d,h])=>{
 const {num,den,next}=test(d,h);return [num,den,next].join("/");
});
if(got.join()!=="637875/143064163/32,0/1/,72900/3866599/36,100/51243/36,0/1/,18225/3866599/14,100/51243/306")throw Error(got);
```
