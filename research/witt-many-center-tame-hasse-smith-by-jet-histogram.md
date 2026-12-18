# Many close Hasse centers: tame Smith precision from the jet histogram

This extends the [two-center Smith formula](https://github.com/eliottcassidy2000/math/blob/fee339052fbbc9fa042a56011cb23cbd89db62ed/research/witt-two-center-hasse-smith-ferrers-formula.md). Center i carries h_i consecutive Hasse reads starting at order zero. Put n=Σh_i. Work over Z_p with p≥n and suppose all pairwise differences of centers have the same valuation v. With R_t=Σ_i max(h_i−t,0), the q-th determinantal valuation and q-th Smith exponent are
```
Δ_q = v Σ_(t≥1) max(0, q−t−R_t),
e_q = v · # {t≥1 : t+R_t < q}.
```
So the full profile depends on the jet lengths and common depth, not the normalized locations. Three packets of two reads give (0,0,1,2,4,5) in units of v; packets (4,1,1) give (0,0,0,0,4,5).

## Proof
Translate a center to zero and divide normalized centers by p^v, so their residues are distinct. For any q-minor on column degrees D and row orders J, factor p to the power v(Σ_D d−Σ_J j) from the determinant. A nonzero determinant term must match each order ≥t to a distinct degree ≥t, and there are at most R_t available such rows. Hence the count difference at level t is at least max(0,#(D∩[t,∞))−R_t). Sum these bounds; they are simultaneously smallest for D={0,...,q−1}.

On those initial columns, the residue-field rank of the normalized rows of order ≥t is min(max(q−t,0),R_t). Apply the t-th derivative in the domain: all factors of its binomial or factorial changes are units because p≥n. This leaves complete Hasse packets of orders 0 to h_i−t−1 at distinct residue points, whose rank is maximal by polynomial CRT. Greedily choose independent rows in descending order, continuing down to zero. At every level the number chosen is the rank of that level. The normalized minor is therefore a unit and its scale factor attains the lower bound simultaneously. Successive differences give e_q.

If an arbitrary bank splits into separate residue classes, the monic center-power products of different classes have unit resultants. Integral polynomial CRT splits the read map by those classes, so the exponents are the multiset union of the individual profiles. This covers configurations where each residue-class block has a single collision depth, possibly different between blocks. Wild primes and multi-depth blocks require additional work; these are reconstructed scalar chart reads, not the simultaneous original Witt probes.

Replay: 774 determinantal valuations checked against all minors, for different center placements and depths.

```js
console.log((()=>{
const subsets=(n,k,i=0)=>k===0?[[]]:Array.from({length:Math.max(0,n-k-i+1)},(_,j)=>j+i).flatMap(j=>subsets(n,k-1,j+1).map(x=>[j,...x]));
const det=(A)=>A.length===0?1n:A[0].reduce((s,c,i)=>s+BigInt(i%2?-1:1)*c*det(A.slice(1).map(r=>r.filter((_,j)=>j!==i))),0n);
const C=(n,k)=>k===0?1n:k>n?0n:BigInt(n)*C(n-1,k-1)/BigInt(k);
let checked=0, examples=[];
for(const hs of [[1,1,1],[1,2,2],[2,2,2],[3,1,1],[2,2,1,1],[4,1,1],[1,1,1,1,1,1],[2,4]])
for(const p0 of [7,11,13])for(const v of [1,2,3])for(let chart=0;chart<2;chart++){
const p=BigInt(p0),n=hs.reduce((a,b)=>a+b,0),rows=hs.flatMap((h,i)=>Array.from({length:h},(_,j)=>[i,j]));
const A=rows.map(([i,j])=>Array.from({length:n},(_,d)=>d<j?0n:C(d,j)*(BigInt(chart?2*i+1:i)*p**BigInt(v))**BigInt(d-j)));
const val=(x)=>{if(x===0n)return 1e9;let y=0;while(x%p===0n){x/=p;y++}return y};
let ds=[0];for(let q=1;q<=n;q++){
let got=1e9;for(const I of subsets(n,q))for(const J of subsets(n,q))got=Math.min(got,val(det(I.map(i=>J.map(j=>A[i][j])))));
let want=0;for(let t=1;t<q;t++)want+=v*Math.max(0,q-t-hs.reduce((s,h)=>s+Math.max(0,h-t),0));if(got!==want)throw Error(JSON.stringify({p0,v,q,got,want}));ds.push(got);checked++;
}
 if(p0===7&&v===1&&chart===0)examples.push([hs,ds.slice(1).map((y,j)=>y-ds[j])]);
}
return {checked,examples};
})())
```
