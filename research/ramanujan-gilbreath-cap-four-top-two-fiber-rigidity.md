# The only two largest and two second-largest cap-four boundary records

Let k≥6 and n=k−2. For cap-four input heights, the [global cap-four result](https://github.com/eliottcassidy2000/math/blob/91406342d9c4cf27837d5caabf2f0147dd1fb5c6/research/ramanujan-gilbreath-cap-four-exact-largest-boundary-fiber.md) gives maximum M=(3^n+2n+3)/4. The two largest records have equal odd endpoints (1,1) or (3,3). The only two second-largest records have opposite odd endpoints (1,3) or (3,1) and size M−1. In all four records every remaining preapex boundary value is 1, and the apex is 0.

## An opposite endpoint loses precisely one parity fiber

Use the reduction in the global result to odd endpoints and even interiors, and write the halved interior as a=p+2q, with parity tape p and q permitted only at its zero sites. A record asking for 1 at all subsequent steps asks that the first inner q-boundary value is zero at an endpoint initially 1. An endpoint initially 3 asks for q=1 at that first site if its parity is zero (if the parity is one, its value is already a=1). At later depths the same record requests q=0, for every inner parity tape. The homogeneous kernel is independent of endpoint values, as in the earlier proof.

For p different from the all-zero word, put q=1 exactly on the leading zero run if the left endpoint is 3, and on the trailing zero run if the right endpoint is 3. These runs are disjoint. After one gated XOR step, q vanishes: equal bits cancel inside each run, and crossing any odd site kills q. This gives a solution for all choices of odd endpoints. For p all zero, the left boundary asks q=(endpoint-dependent bit,0,…,0) on the successive inner left edges. Ordinary binary Pascal inversion forces the entire q-row to be constant, equal to that bit. The right initial requirement is therefore compatible iff the endpoints agree. This parity tape had exactly one solution for equal endpoints, proving the loss of exactly one for opposite endpoints.

## Why no other record gets this close

For k≥8, the end-block table of the global result bounds every excluded parity regime by ≤168·3^(n−6), already less than M−1. In the remaining regime a different record must ask for a 3 at one nonfinal boundary (the apex is even and the all-1 preapex record has apex zero). Receiving 3 forces that inner parity bit to vanish because an inner odd value, necessarily 1, sends either odd outer value to 1. The bit is a nonzero Pascal linear functional ℓ(p) of the initial inner parity word.

Among the M canonical interiors (first and last nonzero ternary values 1), at least 3^(n−3) have ℓ(p)=1. If ℓ uses an interior coordinate other than the two extremes, fix both extremes to 1 and every other coordinate arbitrarily; varying the named coordinate over {0,1,2} achieves the required parity at least once. If ℓ uses just one extreme, fixing both extremes to 1 works for all middle entries. If it is the sum of the two extremes, fix the first position and the penultimate position to 1, the last to 0, and vary the intervening positions. Thus any request for 3 loses at least 3^(n−3)>1 of the per-parity capacity budget from the canonical record. A nonzero apex when all previous boundaries read 1 is impossible, since the last difference is |1−1|. This covers all long widths. The finite checks at k=6,7 give (maximum, second, multiplicities) = (23,22,2,2), (64,63,2,2); combined with the explicit four records they complete the proof.

This distinguishes actual equality records, not just their parity pattern or their near-identical sizes. It is a finite-alphabet arbitrary-drive observer theorem, not a statement about consecutive prime strips.

```js

function sig(a,both){
 let l=0,r=0;while(a.length){l=5*l+a[0];r=5*r+a.at(-1);a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));}
 return both?l+"/"+r:String(l);
}
function words(k,run){
 const a=Array(k).fill(0);
 function gen(i){if(i===k){run(a);return;}for(let j=0;j<5;j++){a[i]=j;gen(i+1);}}
 gen(0);
}
function increment(M,k){M.set(k,(M.get(k)??0)+1);}
const good=new Map(),bad=new Map();
words(4,a=>increment((a[0]&1)&&!a.slice(1).some(x=>x&1)?good:bad,sig(a,false)));
if(Math.max(...good.values())!==14||Math.max(...bad.values())!==12)throw Error("local bound");
const fs=[];
for(let k=2;k<=7;k++){
 const M=new Map;words(k,a=>increment(M,sig(a,true)));
 let v=0;for(const x of M.values())v=Math.max(v,x);fs.push(v);
}
if(String(fs)!=="1,2,4,9,23,64")throw Error(fs);

for(const [k,m] of [[6,23],[7,64]]){
 const M=new Map;words(k,a=>increment(M,sig(a,true)));
 for(const target of [m,m-1]) if([...M.values()].filter(x=>x===target).length!==2)throw Error(k);
}
```
