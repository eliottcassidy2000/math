# Sharp-width Gilbreath records have no universal comparison address

Four pairs of positive half-gap tapes at the [sharp width thirteen](https://github.com/eliottcassidy2000/math/blob/9571c5c540814d028e2030307e8c0887d5bd149b/research/gilbreath-fourgram-sharp-all-prime-admissible-width-thirteen.md) rule out any **single fixed adjacent-input comparison**, even with the full three-way answer. Every pair shares both four-letter ends, the complete directed four-gram inventory, and admissible common starts for every prime. The first failures differ.

| Pair | First tape | Second tape | First failures |
|---|---|---|---|
| 1 | 1 2 4 8 18 4 8 16 2 4 8 16 2 | 1 2 4 8 16 2 4 8 18 4 8 16 2 | 4, 6 |
| 2 | 1 2 4 8 10 8 10 8 19 8 10 8 4 | 1 2 4 8 10 8 19 8 10 8 10 8 4 | 8, 6 |
| 3 | 1 2 4 8 16 2 4 8 61 2 4 8 1 | 1 2 4 8 61 2 4 8 16 2 4 8 1 | 6, 4 |
| 4 | 1 2 4 8 6 6 6 70 8 6 6 70 3 | 1 2 4 8 6 6 70 8 6 6 6 70 3 | 7, 6 |

For a tape set (D_0(i)=a_i) and (D_{d+1}(i)=|D_d(i)-D_d(i+1)|), with zero-based indices. A named comparison is `sign(D_d(x)-D_d(x+1))`. The four sets of differing comparison addresses have empty intersection among all 78 addresses. Therefore a fixed address cannot determine the answer given the record, regardless of its decoder or of how it maps a sign/tie to a bit. This is stronger than the failure of a particular modular gap bit. On these four pairs two addresses suffice, `(0,5)` and `(4,6)` (one can distinguish the indicated pairs with their three-way outputs). This is not a universal two-address upper bound or a lower bound for choosing an address after seeing the record.

## Replay and the wheel

Check joint rather than just individual admissibility: starting from zero, collect twice the cumulative sums on both tapes. Modulo each prime below 29 this union misses at least one residue, and all larger primes have more residue classes than the union has elements (at most 28). A common start phase can therefore be used at each prime. These are synthetic allowable prime offsets, not a claim of consecutive prime realization and not a failure on the wall rooted at 2.

The Collatz comparison analogue is precise about the quantifiers: an address fixed before inspecting the path/record loses a boundary event, even though a record-dependent marked comparison may retain it. The next question is whether any *one record* actually needs two comparison reads, or whether one per-record address always works.

```js
const pairs=[[[1,2,4,8,18,4,8,16,2,4,8,16,2],[1,2,4,8,16,2,4,8,18,4,8,16,2],4,6],[[1,2,4,8,10,8,10,8,19,8,10,8,4],[1,2,4,8,10,8,19,8,10,8,10,8,4],8,6],[[1,2,4,8,16,2,4,8,61,2,4,8,1],[1,2,4,8,61,2,4,8,16,2,4,8,1],6,4],[[1,2,4,8,6,6,6,70,8,6,6,70,3],[1,2,4,8,6,6,70,8,6,6,6,70,3],7,6]];
function fail(a){a=a.slice();for(let t=0,n=a.length;n>0;t++,n--){if(a[0]!==1)return t;for(let i=0;i<n-1;i++)a[i]=Math.abs(a[i]-a[i+1]);}return a.length;}
function cmp(a,b){let S=0n,k=0n;while(a.length>1){let c=[],d=[];for(let i=0;i<a.length-1;i++,k++){let x=a[i]-a[i+1],y=b[i]-b[i+1];if(Math.sign(x)!==Math.sign(y))S|=1n<<k;c.push(Math.abs(x));d.push(Math.abs(y));}a=c;b=d;}return S;}
function admits(A,B){let o=a=>{let t=0;return [0,...a.map(v=>t+=2*v)]},a=o(A),b=o(B);return [2,3,5,7,11,13,17,19,23].every(p=>new Set([...a,...b].map(v=>v%p)).size<p);}

function record(a){return JSON.stringify([a.slice(0,4),a.slice(-4),a.slice(3).map((_,i)=>a.slice(i,i+4).join(",")).sort()]);}
function bit(d,x){return 1n<<BigInt(d*(25-d)/2+x);}
let all=(1n<<78n)-1n;
for(const [A,B,f,g] of pairs){
 if(record(A)!==record(B)||!admits(A,B)||fail(A)!==f||fail(B)!==g||f===g)throw Error("pair");
 const s=cmp(A,B);
 if(!(s&(bit(0,5)|bit(4,6))))throw Error("menu");
 all &= s;
}
if(all)throw Error("universal single address survives");
```
