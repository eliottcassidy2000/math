# The 140077 rigidity obstruction is nonvacuous: an explicit 19-site witness

The [all-order rigidity audit](https://github.com/eliottcassidy2000/math/commit/020062e4c1b9624c28cf986af57d1c64e7e1e9b9) shows every tournament with H=140077=7·20011 is rigid. Here is a literal realization (so the result is nonvacuous). It is obtained from the archive's [compressed F1 two-apex separator](https://github.com/eliottcassidy2000/math/blob/acd0a9d8bd7e05640060f71fb3bcaa4c2208c162/05-knowledge/results/chanpak_moonshine_prime_blocks_20261118/POLYGON_COMPLETION_AND_PRIME_COUNTS.md), not from the excluded seven-orbit stock.

For (b,e)=(235,403), the recurrence F gives F(234)=157 and F(402)=289. Thus H=235·403+157·289−1=140077. The outgoing masks indexed by sites 0,...,18 are

    [254,508,248,496,224,448,384,256,262165,262655,1023,264191,266239,8191,278527,294911,65535,131071,206079]

Bit j of row i is 1 iff i→j. Exact subset DP independently counts 140077 paths, without using the F1 count formula. Thus this tournament is rigid by the preceding theorem. The address (235,403) is one of seventeen unordered positive-address solutions of the compressed F1 formula; because F1≥be (each F≥1), a search b≤e and be≤140077 is exhaustive for this particular formula, not for all tournament constructions. Five address pairs have 19 vertices, none smaller in this grammar. No absolute minimum-order claim.

```js
function F(u){let g=1;while(u){let x=u>>1;if(!(u&1))g+=x+(x&1);u=x}return g}
function C(v){const n=v?32-Math.clz32(v):0;return [...Array(n)].map((_,i)=>(((1<<n)-1)^((1<<(i+1))-1))|(((v>>i)&1)<<n)).concat(((1<<n)-1)^v)}
function join(b,e){let A=C(b-1),B=C(e-1),l=A.length,r=B.length,x=l-1,y=l+r-1,R=A.slice();
 for(let i=0;i<r;i++){let z=0;for(let j=0;j<r;j++)if(B[j]>>i&1)z|=1<<j;R.push((z<<l)|((1<<l)-1))}R[y]^=1<<x;R[x]|=1<<y;return R}
function H(A){let n=A.length,N=1<<n,D=new Uint32Array(N*n);
 for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;
 for(let S=1;S<N;S++)for(let v=S;v;v&=v-1){let i=31-Math.clz32(v&-v),c=D[S*n+i];if(c)for(let w=A[i]&~S;w;w&=w-1){let b=w&-w;D[(S|b)*n+31-Math.clz32(b)]+=c}}
 return D.slice((N-1)*n).reduce((s,x)=>s+x,0)}
const A=join(235,403);for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)if(((A[i]>>j)&1)+((A[j]>>i)&1)!==1)throw Error("not tournament");
const h=H(A);if(h!==140077)throw Error("wrong target");
const target=140077,solutions=[];
for(let b=1;b*b<=target;b++)for(let e=b;e*b<=target;e++)if(b*e+F(b-1)*F(e-1)-(b%2)*(e%2)===target)solutions.push([b,e]);
if(solutions.length!==17||Math.min(...solutions.map(([b,e])=>C(b-1).length+C(e-1).length))!==19)throw Error("address audit");
```

This is an exact positive instance of Chan–Pak, not universal coverage. The group-theoretic obstruction forces a different construction interface, rather than preventing the number from occurring.

## Follow-up: the minimum order is 12, and every minimal witness is strong

Two independently found 12-vertex literal witnesses have outgoing rows respectively

    [1460,481,2442,4083,2726,580,2197,1056,1264,1479,2166,931]
    [1270,96,3458,3927,3270,2460,3748,2826,3667,3127,162,1027]

The same H recurrence above independently verifies 140077 on both; the public [first witness's proof/replay](https://github.com/eliottcassidy2000/each-problem/commit/cf508a045cbc4c3cffc1107855cb977d87fe97be) also uses odd-cycle packing and tests strength. These supersede the 19-site witness in size, not in its different construction grammar. The [archived order-11 census](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-4889-the-hamiltonian-path-spectrum-by-order-and-by-value-exact-censuses-to-order-11-resolved-by-cyclic-triangles-least-orders-strong-windows-level-floors-and-the-zone-law.md) over 903753248 classes gives max H(11)=95095, independently reported by [Gordon Royle's original computation](https://mathoverflow.net/questions/415359/maximum-number-of-hamilton-paths-in-a-tournament-on-n-vertices), [OEIS A038375](https://oeis.org/A038375). A direct replay of the stated Paley maximizer gives 95095; this checks attainment, not the exhaustive upper-bound census itself. Insertion monotonicity or sink padding now excludes every order ≤11. Thus using the recorded exact order-11 maximum, the least order is exactly 12. 

For any H=7p with p=20011, the SCC product and the known impossibility of a tournament with H=7 imply exactly one nontrivial strong component; if two nontrivial factors occurred they would have to be 7 and p. All remaining SCCs are singletons. Therefore every minimum-order realization is strong (otherwise remove singleton padding). Together with the all-order rigidity theorem, every 12-site witness is both strong and rigid. This does not assert that all 12-site witnesses are isomorphic, or settle any higher-order spectrum.
