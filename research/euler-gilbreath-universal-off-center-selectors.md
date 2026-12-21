# Fixed one-cell collars beyond centered selectors

[Shannon's centered-selector theorem](https://github.com/eliottcassidy2000/math/blob/77314e37681340941062ff7bfa8e38d97cb70052/research/shannon-gilbreath-mersenne-tile-fixed-collar-classification.md) makes the centered selector special to Mersenne widths. Removing the centering exposes a different exact invariant. Width **51** has two universal interior addresses, **17 and 34**, with a fixed one-zero append, even though its center 25 has no fixed append. These are the only two nonzero addresses for width 51.

## Squarefree residue-bank reduction

Let H be the orbit of 1 under doubling modulo odd b. For r blocks and one appended zero the apex coefficient row has binary depth d=br. A mark at residue a in [1,b−1] is read iff a bit-submask of d has residue a. No end correction is needed: the complementary submask is a positive number congruent to b−a, so the original submask lies at most at d−b+a, exactly the last mark of that residue.

Take any nonempty multiset of bit-power residues summing to zero mod b. Repeatedly replace two equal residues h by 2h. The number of atoms decreases and each new atom represents a disjoint subset of original bits. At termination the residues form a nonempty squarefree zero-sum subset of H. Hence if a occurs as a subset sum in *every* nonempty squarefree zero-sum subset of H, it occurs in every possible tape. Conversely realize any such subset by distinct positive binary powers with exactly its residues. Their sum is a positive multiple of b, giving a depth which fails whenever the subset misses a. This proves an exact finite criterion involving just 2^ord_b(2) banks, regardless of the number of tiles.

At b=51, H={1,2,4,8,13,16,26,32}. The nonempty squarefree zero-sum banks are
`{1,2,16,32}`, `{2,4,13,32}`, `{1,8,16,26}`, `{4,8,13,26}`, and all of H. Their subset-sum residue sets intersect in exactly {0,17,34}. In particular 17+34=51 is exposed in each bank, in different ways (1+16 or 4+13 on the 17 side).

Putting one independent bit at each translated copy of 17, or at each copy of 34, gives a balanced literal apex for every r after the one-zero append. The spacing 51 and the margins at the ends keep the isolated-mark depth-three stencils binary. Consequently the XOR coefficient of at least one independent bit certifies balance, not just parity of an unbounded literal value.

## Additional check

The following state walk avoids enumerating all subsets when the doubling period is large. A state keeps the current total residue and subset-sum mask; because masks grow, a state containing all still-universal addresses cannot later exclude any. Arrival at residue zero after at least one bit gives an exact test. Up to width 155, the only odd widths with any nonzero universal address here are 7,15,31,51,63,127; at the Mersenne widths every address works. This is a finite census, not a classification of noncentered selectors at all odd widths.

```js
const calc=function calc(b){let H=[1],x=2%b;while(x!==1){H.push(x);x=2*x%b;}let J=(1n<<BigInt(b))-1n,possible=J;let seen=new Set(),q=[[0,1n]];const rot=(x,h)=>((x<<BigInt(h))|(x>>BigInt(b-h)))&J;for(let i=0;i<q.length&&possible>1n;i++){let [z,M]=q[i];for(let h of H){let N=M|rot(M,h),t=(z+h)%b;if(t===0)possible&=N;if((N&possible)===possible)continue;let k=t+"-"+N;if(!seen.has(k)){seen.add(k);q.push([t,N]);}}}return [b,Array.from({length:b},(_,i)=>i).filter(i=>possible>>BigInt(i)&1n),q.length];};
const W=[];
for(let b=5;b<=155;b+=2){const [n,a]=calc(b);if(a.length>1)W.push([n,a.length,a]);}
if(W.map(x=>x[0]).join()!=="7,15,31,51,63,127" ||
   W.find(x=>x[0]===51)[2].join()!=="0,17,34")throw Error("census");
```

No claim about prime realization or Gilbreath's leading wall is implied.
