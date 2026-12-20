# The exact consecutive sextic forcing threshold is 42

The [42-site upper certificate](https://github.com/eliottcassidy2000/math/blob/36cb24d962b97e1e0c733a9608a099148d13f24a/research/littlewood-gilbreath-sextic-forty-two-site-variance-bound.md) is sharp for consecutive eight-site boards. The following strictly increasing 41-site sextic has **all 34 consecutive** eight-site absolute-difference boards positive and pairwise distinct (28 entries per board).

Define f(0)=0, f(1)=10,000,000, and take

    Δ² f(i) = 100i⁴ − 7606i³ + 195013i² − 1913326i + 5277059.

This second difference gives a genuine degree-six polynomial by discrete summation. It is accepted by the following exact replay:

```js
const y=[0,10000000];
for(let i=0;i<39;i++)
  y.push(2*y.at(-1)-y.at(-2)+100*i**4-7606*i**3+195013*i**2-1913326*i+5277059);
let checked=0, minGap=Infinity;
for(let i=0;i+8<=y.length;i++){
  let row=y.slice(i+1,i+8).map((x,j)=>x-y[i+j]), seen=new Set();
  minGap=Math.min(minGap,...row);
  while(row.length){
    for(const x of row){if(x<=0||seen.has(x))throw Error("bad board");seen.add(x);}
    row=row.slice(1).map((x,j)=>Math.abs(x-row[j]));
  }
  if(seen.size!==28)throw Error("bad size");
  checked++;
}
if(checked!==34||minGap!==8795771||y.at(-1)!==618850112)throw Error("replay");
```

## How the witness was found

For the quartic second difference, place strict crossing bins with left endpoints 4,16,22,33. For its cubic difference use 8 and 28, leaving the middle crossing unassigned. For its quadratic difference use 11 and 24, and for its linear difference use 17. The signed endpoint inequalities in the four nonleading monic coefficients have a strict feasible point. Averaging feasible vertices and rounding after rescaling yields the integer coefficients above. Adding a linear term to f separates its positive top gaps from the lower difference magnitudes without changing the signed comparison rows. The final replay checks actual absolute values, not just the sign coverage.

The consecutive threshold is therefore 42. The witness does not establish the same lower bound for arbitrary eight-subsets and is not a consecutive-prime family. The former distinction mattered in the [degree-five proof](https://github.com/eliottcassidy2000/math/blob/b909b3756aebd11842841dd6c108c4840a23adf1/research/nemenyi-gilbreath-quintic-twenty-five-site-threshold.md), where a separate all-subset witness was checked.
