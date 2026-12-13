# Exact certificates for length-two Lucas bands

Read [raw-mark query costs](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/lucas-interval-veto-and-raw-probe-complexity.md), [interval tomography](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/interval-polynomial-cut-tomography.md), and [the sparse cancellation test](https://github.com/eliottcassidy2000/math/commit/6a5ced3041e45636fa5f7687f4f6ff49e96cbef8). If the actual word is available, what is the **fewest marks needed to certify its apex to someone who has not seen it**? This is not an adaptive algorithm for learning an unknown word.

## Shortest certificates are independent sets with a parity gate

For a simple graph G let H(z)=XOR over edges uv of z_u z_v. This includes a length-two Lucas band as a disjoint union of paths and isolated marks. Set
```
E_z = {v : the number of its neighbors marked 1 is even}.
```
A reveal set certifies the apex iff its complement is an independent set of the induced graph G[E_z]. In particular the shortest certificate has |V|−α(G[E_z]) entries, computable in linear time for paths. The weighted version saves the maximum possible weight of such an independent set. This remains true for cold and hot words, and no global bias is assumed.

**Proof.** On substituting the revealed bits in the unique multilinear polynomial over F₂, a hidden-hidden edge leaves an uncancelled quadratic term. If there is no such edge, the remaining coefficient of each hidden variable is exactly its actual neighboring sum, since its neighbors are then all revealed. The restricted result is constant precisely when each such sum vanishes. Thus the residual gate is the literal first difference along the graph adjacency: for an interior path vertex, the two neighbors must agree to make that vertex eligible.

For a consecutive path, greedily omitting the first eligible vertex and then skipping its immediate neighbor gives the maximum unweighted savings (one per two positions in each run of eligible marks). For any isolated mark omission is automatic. The same criterion on the all-zero word in an arbitrary graph reduces to the ordinary minimum vertex cover; the efficient algorithm here needs the path structure.

## Exact fair-coin mean for a path on N sites

Sample the *top* marks independently and fairly. Let C_N be its minimum number of certificate entries. Then
```
E C_N = 2N/3 − (1−(−1/2)^N)/9 − [N odd]·2^(−N).
```
In particular a long path needs about two-thirds of its marks for a shortest certificate of a typical known word, even though the [worst-case unknown-input procedure](https://github.com/eliottcassidy2000/math/commit/b4b035613f003bacbe746de907dbbcf5d0944180) can need all but one. For instance the five-site Lucas path has mean 51/16 = 3.1875.

**Derivation.** The F₂ adjacency matrix of an even path is invertible; for an odd path its kernel is one-dimensional, the vector supported at even sites in zero-based numbering (use the neighbor recurrence with zero beyond the endpoints). Therefore the eligibility bits e=1+Az are fair independent when N is even. For odd N they are fair independent subject to XOR over even sites being the parity of their count. For independent fair e, the expected maximum number of omissions U_N obeys U_N=(U_(N−1)+1+U_(N−2))/2, U_0=0,U_1=1/2. This gives U_N=N/3+(1−(−1/2)^N)/9.

For odd N, conditioning on the parity leaves the entire strict prefix unchanged in distribution, so only the last greedy selection's expectation changes. Write X_j=e_j(1−X_(j−1)), X_(−1)=0, and let v_j be the expectation of X_j times (−1) to the sum of the even-index e through j, under the independent bits. Then v_0=−1/2. Each subsequent odd index multiplies v by −1/2, and each even index by +1/2, by averaging the last independent bit. The required parity sign at j=N−1=2k is (−1)^(k+1), so conditioning adds exactly 2^(−N) to the greedy count. This proves the displayed mean. The correction is a literal boundary mark, not independent Bernoulli thinning at every vertex.

## Any fixed common bias

Let p be the top bias, q=1−p, and r=pq. For 0<p<1 the path's mean fraction of omitted sites tends to
```
μ(p) = p³/(1+p) + q³/(1+q) + pq(p²+q²)/(1−pq)
     = (1−r−3r²)/(2−r−r²).
```
Thus E C_N=(1−μ(p))N+O_p(1). To derive the formula, away from the endpoint let W_ab be the stationary probability that the last two input bits are a,b and that their associated previous greedy flag is one: just before computing the flag X_i, take the two bits z_(i−1),z_i and flag X_(i−1). With π_1=p, π_0=q, the next bit c is fresh. The event X_i=1 requires c=a and X_(i−1)=0. Consequently W_bc=π_c(π_cπ_b−W_cb). Solve the two scalar and two coupled equations and sum their four entries. A common-bit coupling of the stationary and path-end procedures coalesces once an interior test has unequal neighbors; among tests spaced three apart these failures occur independently with probability 2pq. This bounds the total mean endpoint discrepancy by a constant depending only on p. The formula tends to 1/2 omitted when p tends to either endpoint and gives 1/3 at p=1/2. Actual primes are not modeled as independent marks here.

## Exact small checks

```js
function greedy(x,n){
 let past=0,omit=0;for(let i=0;i<n;i++){
   const left=i?x>>(i-1)&1:0,right=i+1<n?x>>(i+1)&1:0;
   past=+(left===right&&!past);omit+=past;
 }return omit;
}
const pc=x=>{let k=0;for(;x;x&=x-1)k++;return k};
const apex=x=>pc(x&(x>>1))%2;
for(let n=1;n<=10;n++){
  const N=1<<n,F=N-1;let total=0;
  for(let x=0;x<N;x++){
    const u=greedy(x,n);total+=n-u;
    if(n>6)continue;
    let best=n;
    for(let hide=0;hide<N;hide++){
      let ok=true;
      for(let v=hide;;v=(v-1)&hide){
        if(apex((x&(F^hide))|v)!==apex(x)){ok=false;break;}
        if(!v)break;
      }
      if(ok)best=Math.min(best,n-pc(hide));
    }
    if(best!==n-u)throw Error("exact certificate");
  }
  const exact=2*n/3-(1-(-.5)**n)/9-(n&1?1/N:0);
  if(Math.abs(total-N*exact)>1e-9)throw Error("mean");
}
```
