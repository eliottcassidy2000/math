# Which dyadic carries survive several shore quotas?

This extends [Hadamard's one-total Smith presentation](https://github.com/eliottcassidy2000/math/commit/b15b3a9b350783d57f96908f079d18bee3db3704) and the [even-port atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-even-modulus-odd-cycle-gluing.md). It is about the marked loss decoder and integer-weighted linear quotas, not arbitrary unmarked graphs in Erdős #600. The even moduli are an algebraic extension of the odd Catalan tables.

## Presentation and exact flag

Take an undirected contact graph with vertex labels r_v. Read r_u+r_v at every edge and the vector sum Σ w_v r_v, with w_v in Z^q. Choose a rooted spanning forest and let σ_v=(-1)^(tree distance to root). The weighted shore vector of a component is Σ σ_v w_v. Put these columns in B for the bipartite components and A for the nonbipartite ones. Let o be the number of columns of A and β the cycle rank.

Use tree-edge readings and root labels as integer coordinates, then remove the tree rows and columns by unimodular elimination. Keep one odd chord with root coefficient +2 in each nonbipartite component. All other chord rows have zero root coefficient after subtracting multiples of the retained rows. The comparison group before reduction is Z^(β−o) ⊕ E, where H=Z^q/im B and
```
E = (Z^o ⊕ H) / < (2e_j, a_j): j=1,...,o >,
a_j = column A_j in H.
```
Thus H injects into E, with quotient (Z/2)^o. At odd moduli the 2 is invertible and only the H part and the free chord rows survive.

For e≥1,
```
H ∩ 2^e E = 2^eH + 2^(e−1)<a_j>.
|E/2^e E| = 2^(o−r_e) |H/2^eH|,
r_e = rank of the marked columns in H/(2H + H[2^(e−1)]).
```
Indeed, multiplying each new generator by 2^e gives −2^(e−1)a_j, and a marked column maps to zero in 2^(e−1)H/2^eH precisely when it belongs to 2H+H[2^(e−1)]. In Smith coordinates for H, this is the binary rank on just the free coordinates and the cyclic coordinates with exponent at least e. In particular r_e is decreasing. At q=1 this specializes to a single shared carry for a single total, with bipolar shore gcd g as in Hadamard's formula.

There is an equivalent complete description of the 2-primary Smith changes. Put d_e=r_e−r_(e+1). For each e, lengthen d_e factors of order 2^e in H to order 2^(e+1), and append o−r_1 factors of order 2. Free rank and all odd-primary factors are unchanged. The number of available factors at each e is enough since dropping their coordinates lowers rank by at most their number. The proposed list has log-cardinality after reduction 2^e equal to the original plus (o−r_1)+Σ_(t<e) d_t=o−r_e, proving it. Free pivots consume binary factors without changing free rank.

## A five-vertex failure of a single rank to see the scale

A triangle and two isolated vertices suffice. The isolated weights (4,0) and (0,2) give H=C4⊕C2. Make the triangle weighted shore column (1,0) or (0,1) by weighting only its root. Both r_1 are one. In the first chart r_2 is one; in the second it is zero. The respective groups are C8⊕C2 and C4⊕C4. Both have four states mod 2; at mod 4 they have eight and sixteen, respectively. At mod 8 both have sixteen but retain different Smith type. Thus counting parity carries at the first scale alone does not tell when they resolve, nor does a single sufficiently large state count recover the entire group. Any prescribed H and marked columns can be realized at this abstract level by isolated vertices for relation columns and a marked triangle for each a_j; this makes the scale effect realizable, not merely a presentation ambiguity.

The same group feeds the [minimum-support decoder](https://github.com/eliottcassidy2000/math/commit/27506dcf6700844a27f2546d7b1b1e872c9dd8ff). For example, at modulus 2^e the abstract subadditive-cost certificate bound is ⌊log₂ |G|⌋, with |G|=2^(e(β−o)+o−r_e)|H/2^eH|. More locally, if a minimum-support optimum allocates k_J of its steps in a subgroup J of G, dissociation gives k_J≤⌊log₂|J|⌋: all subset sums of just those steps lie in J and must differ. This can price deep steps separately without changing the physical edge costs. It is not a bound for general Erdős #600 absent the marked-chart reduction.

## Independent exact replay

The following compares the full image of the original edge-and-quota map with the presentation for 260 deterministic weighted graphs and three precisions, by enumeration in the target, not Smith routines. For dyadic m the predicted original image size is m^(|V|−#bipartite components)|im[B,(m/2)A]|/2^o.

```js

let seed=19725;
const rng=m=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>8)%m;
const image=(columns,m,dim)=>{
  let s=new Map([[Array(dim).fill(0).join(),Array(dim).fill(0)]]);
  for(const c of columns){const t=new Map();
    for(const v of s.values())for(let k=0;k<m;k++){
      const w=v.map((x,i)=>((x+k*c[i])%m+m)%m);t.set(w.join(),w);
    }
    s=t;
  }
  return s.size;
};
let checks=0;
for(let it=0;it<260;it++){
  const n=1+rng(5),q=1+rng(3),E=[],D=Array.from({length:n},()=>[]);
  for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)if(rng(2)){E.push([u,v]);D[u].push(v);D[v].push(u);}
  const w=Array.from({length:n},()=>Array.from({length:q},()=>rng(13)-6));
  const s=Array(n).fill(0),B=[],A=[];let o=0;
  for(let u=0;u<n;u++)if(!s[u]){
    const Q=[u],W=Array(q).fill(0);s[u]=1;let odd=false;
    for(const v of Q){
      for(let j=0;j<q;j++)W[j]+=s[v]*w[v][j];
      for(const z of D[v])if(!s[z]){s[z]=-s[v];Q.push(z);}else if(s[z]===s[v])odd=true;
    }
    (odd?A:B).push(W);o+=Number(odd);
  }
  const beta=E.length-n+A.length+B.length;
  const columns=w.map((wv,v)=>E.map(uv=>Number(uv.includes(v))).concat(wv));
  for(const m of [2,4,8]){
    const direct=BigInt(image(columns,m,E.length+q));
    const pred=BigInt(image(B.concat(A.map(c=>c.map(x=>x*(m/2)))),m,q))*BigInt(m)**BigInt(n-B.length)/2n**BigInt(o);
    if(direct!==pred)throw new Error(JSON.stringify({m,n,w,E,direct:String(direct),pred:String(pred)}));
    checks++;
  }
}
console.log(checks);
```
