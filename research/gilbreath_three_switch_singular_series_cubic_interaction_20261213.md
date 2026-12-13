# Three erased Gilbreath switches retain an exact cubic prime-weight interaction

The concurrent [shortest shared-wheel cap-ten cube](https://github.com/eliottcassidy2000/math/commit/3c891055db34e56408779bee2dde135a13ee34e7) already proves that an actual cap-ten cube can retain a cubic interaction. The additional result here is a collision-free mechanism at a single prime of every order, with a negative cubic interaction in a separate unrestricted-gap example. The [two-switch span-54 calculation](https://github.com/eliottcassidy2000/math/commit/c574de22bfaae55b795eee62d723dea65f0a5528) shows that dynamically independent switches need not have independent prime weights. Here the prime weight is not even a product of **pairwise** factors. More strongly, a single prime can carry interactions of arbitrary order without **any overlapping novel residues** between switches.

For a set of $n$ integer offsets $W$, let $\nu_p(W)$ be the number of its occupied residues mod $p$. Use the standard prime-tuple singular series, whose local factor is $(1-\nu_p(W)/p)(1-1/p)^{-n}$. We compare settings of one bank with constant $n$, so the relative factor comes just from the number of **missing** residues. Past the total span the settings have the same factor. This is exact arithmetic of the singular series, not a claim about observed frequencies. For a finite bank of admissible offsets, actual tuple frequencies would require the [Hardy–Littlewood prime-tuple conjecture](https://annals.math.princeton.edu/wp-content/uploads/annals-v170-n2-p10-p.pdf#page=5), and ensuring the primes are consecutive additionally requires excluding the skipped offsets.

## A shared prime causes high-order effects without collisions

Fix a prime, let $F$ be its fixed occupied set, and suppose the low option of each switch is already in $F$ while its high option adds its own distinct new residue. If $A=p-|F|$ and $s$ is the number of high choices, the relevant factor is $A-s$. In particular, although the new endpoints never collide, the switch variables share one arithmetic factor.

In a positive bank define its order-$k$ interaction as the multiplicative difference, i.e. the exponential of the $k$-fold forward difference of the log weight on the Boolean cube. In the model just described it is strictly below one for every positive interaction order with $A>k$. Indeed the log is $\log(A-x_1-\cdots-x_k)$, whose mixed derivative is $-(k-1)!/(A-\sum x_i)^k$. Integrate over the unit cube. Thus the graph of direct switch collisions does **not** bound the order of prime-weight interactions.

Such a local factor can be built with arbitrarily many one-cut invisible switches. Use the motif
```
0, 4, {6 | 10}, 12, 16.
```
Its two gap words have the same first difference of normalized gaps. For $k$ switches choose $p>100k$ and use a distinct interval of length 16 for each motif modulo $p$ (e.g. origins $100j$). Add one dedicated fixed label congruent to that motif's low pivot modulo $p$. To preserve admissibility simultaneously over all primes, make all actual origins and dedicated fixed labels zero modulo the product of primes through $7k$, using CRT with $p$. Choose the origins far enough apart and all dedicated fixed labels after the last motif. At the other small primes the **union** of options occupies only the residues of $\{0,4,6,10,12,16\}$, which misses a class for 2, 3, 5 and for every larger prime. Every prime above $7k$ sees too few union offsets to rule out a setting. All options have the same first difference globally because the intervening gaps and the end gaps of each motif do not move. This is not a uniform cap-ten construction: the long seams are allowed.

## Exact full example with three switches

Use origins $0,210,420$ and dedicated labels $564,586,600$. The optional offsets are $(6,10),(216,220),(426,430)$ in that order. The fixed labels are exactly the other four in each motif plus the three dedicated labels. All eight settings are admissible and share the entire normalized row after one cut. At prime 29 the low options are already occupied by the dedicated fixed labels, and the three high residues are distinct and otherwise absent. The missing count is $14-s$.

For the **full** singular series the cubic interaction is:
```
prime       local odd-setting product / even-setting product
 19         125 / 128
 29         24167 / 24192
 43         492075 / 492128
 all        25059375 / 25690112
```
Here an odd setting has one or three high choices. Every other prime contributes one to this comparison, including all primes above the span 600. If the bank factored into any products of one- and two-switch terms, every third mixed log difference would be zero. The exact rational above proves a genuinely three-way arithmetic signal for these intercut-erased choices. It does not show that all high-order effects survive cancellation across primes in arbitrary banks.

The [primewise residue-tree test](https://github.com/eliottcassidy2000/math/commit/ad9d6679a523af3381dd4ba568b3b7bc59a22af9) and [independence polynomial](https://github.com/eliottcassidy2000/math/commit/f1e1a24a7132818c196c14935c7c18447c980ea7) are separate exact tools for omitted classes. Here every option passes; what changes is the **joint weight**. The [ternary fault lanes](https://github.com/eliottcassidy2000/math/commit/4a2b75d3f213d9189d74843c8937694e55678095) similarly warn that separate low-order costs need not carry a marked interaction. The open prime task is to bound how much unresolved weight can concentrate on wide and deep traps, not merely certify a named bank.

```js
const F=[0,4,12,16,210,214,222,226,420,424,432,436,564,586,600];
const A=[6,216,426], B=[10,220,430];
const W=Array.from({length:8},(_,m)=>[...F,...A.map((x,i)=>m>>i&1?B[i]:x)].sort((a,b)=>a-b));
const d=w=>w.slice(1).map((x,i)=>(x-w[i])/2-1);
const row=w=>{const x=d(w);return x.slice(1).map((v,i)=>Math.abs(v-x[i])).join(",");};
const prime=n=>{for(let i=2;i*i<=n;i++)if(n%i===0)return false;return true;};
const gcd=(x,y)=>y?gcd(y,x%y):x;
let N=1n,D=1n,marked=[];
if(new Set(W.map(row)).size!==1)throw Error("not erased");
for(let p=2;p<=600;p++)if(prime(p)){
 const z=W.map(w=>p-new Set(w.map(x=>x%p)).size);
 if(z.some(x=>x<=0))throw Error("not admissible");
 const a=BigInt(z[1]*z[2]*z[4]*z[7]), b=BigInt(z[0]*z[3]*z[5]*z[6]);
 if(a!==b){let g=gcd(a,b);marked.push([p,String(a/g),String(b/g)]);N*=a;D*=b;}
}
const g=gcd(N,D);if(N/g!==25059375n||D/g!==25690112n)throw Error("interaction");
console.log(marked,String(N/g),String(D/g));
```
