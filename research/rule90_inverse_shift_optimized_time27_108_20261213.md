# Optimizing the shifted Rule 90 inverse clock at time 27 and 108

Extend the [optimized period-36 result](https://github.com/eliottcassidy2000/math/commit/ad84a7b3566ace585519b573dab6cfd741eb6af5) and the [one-cell recurrence atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/one-cell-circulant-recurrence-and-rule90-readout.md). Allow any fixed shift a on top of Rule 90. Sharp minimum sizes:

| Desired behavior | Ring size | Working shift |
| --- | ---: | ---: |
| Exact autonomous period 27 | 1,387 = 19·73 | 110 |
| Exact autonomous period 108 | 5,548 | 110 |
| Single-cell display of every 27-periodic word | 4,599 = 9·7·73 | 140 |
| Single-cell display of every 108-periodic word | 18,396 | 140 |

The first minimum is strictly below both unshifted (87,381) and shift-by-one (13,797). The appearance of the familiar arithmetic guard primes changes the model's available spatial orders; it does not impose the residue phases of the Selfridge divisibility cover.

**Eliminate the shift before searching.** At a primitive spatial h-th root z, h odd, put v=z+z^−1. As a ranges over shifts, the possible eigenvalues are v⟨z⟩. This coset meets the group μ_s of s-th roots iff v^lcm(h,s)=1, since μ_s·⟨z⟩=μ_lcm(h,s). For s=27, if 27|h and the intersection is nonempty then all 27 choices lie in the coset, including primitive ones. If 27∤h, the intersection consists of a coset of μ_gcd(h,27) inside μ_27, which lies either entirely inside μ_9 or entirely outside it. In this case a primitive output exists iff the coset hits μ_27 but does not hit μ_9. Hence two polynomial powers and gcds exhaust all shifts at each h, without enumerating them. After getting a nonempty possibility, recover good shift residues by individual checks.

The replay evaluates v^L modulo x^h+1 by rotating and XOR-ing once at each set bit of L. It removes roots of orders dividing h/p for primes p|h so all survivors have exact spatial order h. The filter 18|ord_h(2) is necessary for a primitive temporal 27th root in the spatial field. The first surviving primitive h is 1387. For a universal word, a ring could realize the top mode on a root of proper order d|h; thus checking primitive h alone in that part of the search would be invalid. Below 4599, all primitive successful d are 1387 and 4161. The only odd multiples of either below 4599 are 1387 and 4161 themselves. At 4161 the replay checks each qualifying shift on the full ring (the good-shift prefilter must also include shifts arising from order 1387, as handled by the full-ring gcd below).

Temporal primitive orders 1,3,9,27 are each a single irreducible binary factor. Universal readout needs all four of them for one common shift, checked by polynomial gcds against the full ring. Period 108 also requires thickness four; a nonvanishing derivative for either of the even working shifts preserves it. This multiplies each corresponding odd minimum by four.

```js

const bit=i=>1n<<BigInt(i), deg=x=>x.toString(2).length-1;
const rem=(a,b)=>{const d=deg(b);while(a){let s=deg(a)-d;if(s<0)break;a^=b<<BigInt(s)}return a};
function gcd(a,b){while(b){const h=rem(a,b);a=b;b=h}return a}
function quotient(a,b){const d=deg(b);let q=0n;while(a){let s=deg(a)-d;if(s<0)throw Error();a^=b<<BigInt(s);q^=bit(s)}return q}
function od(h){let r=2%h,k=1;while(r!==1){r=2*r%h;k++}return k}
function ng(a,b){while(b){[a,b]=[b,a%b]}return a}
function ps(h){const out=[];for(let d=3;d*d<=h;d+=2)if(h%d===0){out.push(d);while(h%d===0)h/=d}if(h>1)out.push(h);return out}
function pow(h,k){
 const F=bit(h)-1n;
 function rot(x,j){if(!j)return x;return (x<<BigInt(j)&F)|(x>>BigInt(h-j));}
 let j=1,x=1n;while(k){if(k&1)x=rot(x,j)^rot(x,h-j);k>>=1;j=j*2%h}return x;
}
let count=0;const rows=[];
for(let h=3;h<=4599;h+=2){
 if(od(h)%18)continue;
 count++;
 let D=bit(h)|1n, g=gcd(D,pow(h,27*h/ng(h,27))^1n);
 if(g===1n)continue;
 if(h%27){g=quotient(g,gcd(g,pow(h,9*h/ng(h,9))^1n));if(g===1n)continue;}
 for(const p of ps(h)){g=quotient(g,gcd(g,bit(h/p)|1n));if(g===1n)break;}
 if(g!==1n){const choices=[],univ=[];for(let a=0;a<h;a++){const bp=(k)=>{let r=0n;for(let j=0;j<=k;j++)if((j&k)===j)r^=bit(((a*k+k-2*j)%h+h)%h);return r};if(gcd(D,bp(18)^bp(9)^1n)!==1n){choices.push(a);if(gcd(D,bp(1)^1n)!==1n&&gcd(D,bp(2)^bp(1)^1n)!==1n&&gcd(D,bp(6)^bp(3)^1n)!==1n)univ.push(a)}} rows.push([h,choices,univ]);if(univ.length)break}
}
if(rows.map(x=>x[0]).join()!=="1387,4161,4599"||rows[0][1].join()!=="110,462,534,853,925,1277"||rows[2][2].join()!=="140,1901,1904,2695,2698,4459")throw Error(JSON.stringify(rows));
```
