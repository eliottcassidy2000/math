# Rule 218 first-triple delay splits by exact occupied span

For the public finite-pattern comparison, Rule 218 first differs from Rule 90 one update after the first full Rule 90 row containing 111. Normalize the finite seed to have endpoints 0 and n−1 occupied; n is its exact occupied span, not merely an upper bound. Include only mixed-parity seeds.

Exhaustive enumeration gives:

| Exact span n | Mixed seeds | Latest first 111 row | Number of maximizers |
|---:|---:|---:|---:|
| 14 | 4096 | 7 | 1 |
| 15 | 8128 | 5 | 1 |
| 16 | 16384 | 9 | 1 |
| 17 | 32640 | 5 | 2 |
| 18 | 65536 | 9 | 1 |
| 19 | 130816 | 5 | 8 |
| 20 | 262144 | 11 | 1 |
| 21 | 523776 | 5 | 22 |
| 22 | 1048576 | 11 | 1 |
| 23 | 2096128 | 7 | 1 |
| 24 | 4194304 | 13 | 1 |
| 25 | 8386560 | 7 | 2 |
| 26 | 16777216 | 13 | 1 |
| 27 | 33550336 | 7 | 8 |

For every even span tested, only the two endpoints maximize the delay. At odd spans, the latest triple occurs far earlier (roughly n/4 rather than n/2), and a three-pulse seed realizes it in the entire tested range. The maximizer count at odd span can be more than one, even up to reflection. These are exact finite upper bounds, not a proof of the conjectured upper bounds for all spans.

## Two analytic lower families

Define J(d) to be the least odd integer at least (d+1)/2 for odd d. The [exact two-pulse result](https://github.com/eliottcassidy2000/math/blob/89d0b1d45d361326c50ae7fbd0fb9c0ffcf48691/research/rule218-first-three-contact-two-seed-exact.md) gives first triple J(n−1) for an even span n. For odd n>=15, let d be the largest odd integer <=(n−1)/2, and take three pulses at 0,d,n−1. These give first triple J(d) exactly.

Indeed both successive gaps are odd, and their smaller one is d, so the earlier of the two relevant two-pulse triple times is J(d). Up to this time, a three-cell window cannot meet all three causal cones: meeting both outside cones requires 2t+2>=n−1, whereas 2J(d)+2<=d+5<2d<=n−1 for d>=7. Each window therefore sees at most two seed pulses. Before J(d) no pair can show a triple (the two outside pulses occupy the same parity), and at J(d) the witness triple of the closer pair cannot be masked by the third. This supplies sharp examples in the enumerated range and lower bounds at all larger sizes. It does not prove arbitrary mixed seeds obey the same upper bounds.

## Enumeration

A nonnegative bit word encodes the row; the initial pad is guaranteed not to run out before a triple is found (the script aborts if the bound used by the pad is exceeded). The two ordered parity masks require mixed support. Exact span fixes both endpoints, so no extra factor for translations appears. Sites 0 through 26 exhaust the stated range. This is a Rule 90/218 distinction, not a Rule 30 prize or an integer-prime conclusion.

~~~js

function run(n){
 let best=0,wins=[],hist=Array(n+10).fill(0),count=0;
 const high=2**(n-1),end=2**n,odd=0xaaaaaaaa,even=0x55555555,pad=BigInt((n>>1)+6);
 for(let w=high+1;w<end;w+=2){
  if(!(w&odd)||!(w&even))continue;
  count++;let t=0,s=BigInt(w)<<pad;
  while(!(s&(s>>1n)&(s>>2n))){
   s=(s<<1n)^(s>>1n);t++;if(t>Number(pad))throw Error("padding");
  }
  hist[t]++;
  if(t>best){best=t;wins=[];}
  if(t===best)wins.push(w);
 }
 return {n,best,count,hist:hist.slice(0,best+1),number:wins.length,wins:wins.slice(0,100)};
}

const report=Array.from({length:14},(_,k)=>run(k+14));
function J(d){const a=(d+1)/2;return a+(a%2===0);}
for(const row of report){
 const n=row.n,d=n%2===0?n-1:2*Math.floor((n-3)/4)+1;
 if(row.best!==J(d)||(n%2===0&&(row.number!==1||row.wins[0]!==2**(n-1)+1)))throw Error(JSON.stringify(row));
}
console.log(report);
~~~
