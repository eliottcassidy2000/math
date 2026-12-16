# Moore-57: mixed sign masks cannot have a singleton disjoint neighborhood

This extends the [same-rectangle spectral veto](https://github.com/eliottcassidy2000/math/blob/3b4654c6f71a02faf4f1b8622ec3cfc194255eb7/research/moore57-four-shore-carry-spectral-and-rectangle-veto.md), on its **nonzero second-carry branch**. In its notation, for masks 3 and 4 the smaller nonuniversal neighborhood has size **at least two** on every odd opposite shore. At $4\times9$ this removes both mixed signs with $k=1$ on that branch, not all $4\times9$ supports or Moore-57.

Use the actual cross-rectangle row difference $A=x_0-x_1$ after the prescribed sign switch. Modulo 7 its support is exactly the disjoint neighborhood union. The shared Sylvester equation makes it an eigenvector of the right signed clique, with eigenvalue $\varepsilon-1$ (0 or −2). Also the diagonal leaks satisfy $L_{00}=L_{11}$ and $l\le2k$. If $k=1$, the support of $A$ thus has size two or three. Restrict the eigenvector equation to those very coordinates; the terms from every other coordinate vanish.

- On two coordinates a signed edge has eigenvalues +1 and −1. Neither is 0 or −2 modulo 7.
- On three coordinates switch the signs to the all-positive or all-negative triangle, according to their product. Their spectra are $(2,-1,-1)$ and $(-2,1,1)$ respectively over $\mathbf F_7$. Zero is impossible. Only the negative triangle admits −2, and its eigenline has equal absolute classes modulo 7 on all three coordinates. Switching signs back does not change those classes.
- The supported entries of $A$ come from actual odd mixed numerators. Absolute values 1, 3 and 5 belong to distinct classes up to sign modulo 7. Thus the last eigenline forces all three **integer** absolute values to agree, say with common magnitude $a$. Equality of the leak diagonals would now require $49-a^2=2(49-a^2)$: the singleton side has one contribution and the other side has two. This is impossible for $a\in\{1,3,5\}$.

This uses the same row first in the finite-field eigencondition and then in the integral leakage account. Choosing an eigenline independently of the integral rectangle loses the contradiction. The transfer from the [Collatz shared-exponent veto](https://github.com/eliottcassidy2000/math/blob/d1a762132f1696a922355a1e8f7db061e2de3fd1/research/collatz-length67-common-exponent-veto-at-5-and-97.md) and the [Gilbreath shared-input calculation](https://github.com/eliottcassidy2000/math/blob/07ba33e1b2af1650cec32e71e68ee2816303a5d8/research/fermat-gilbreath-shared-middle-parity-box-ceiling-replay.md) is precisely the retention of the same candidate across two tests, not a transfer of their conclusions.

The following exhaustive integer replay checks the local claim directly, without the eigenvalue argument. It enumerates all signs, both candidate eigenvalues and every supported vector over the six allowed signed magnitudes.

```js
let sites=0;
for(const n of [2,3])for(let mask=0;mask<1<<(n*(n-1)/2);mask++){
  let z=0;const S=Array.from({length:n},()=>Array(n).fill(0));
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)S[i][j]=S[j][i]=mask>>z++&1?1:-1;
  for(const e of [0,-2]){
    const v=[];function walk(){
      if(v.length<n){for(const a of [-5,-3,-1,1,3,5]){v.push(a);walk();v.pop();}return;}
      ++sites;
      if(v.every((a,i)=>(S[i].reduce((s,b,j)=>s+b*v[j],0)-e*a)%7===0)){
        if(n!==3||e!==-2||!v.every(a=>Math.abs(a)===Math.abs(v[0])))throw Error("support");
        if(49-v[0]**2===v.slice(1).reduce((s,a)=>s+49-a*a,0))throw Error("leak");
      }
    }
    walk();
  }
}
if(sites!==3600)throw Error("count");
```
