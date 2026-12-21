# Exact largest span-pinned exit fibers on the three-symbol alphabet

For a positive half-gap word w of length n write L(w) for the n successive prefix apices of the absolute-difference triangle. Among words on {1,2,3}, the largest fiber of **(span, L)** has exact size
```
binom(n−1, floor((n−1)/2)).
```
For n>=3 the maximum occurs only at left register (2,1,...,1), and at the span(s) giving a central choice of the number of 3s among the last n−1 symbols. This shows that the noninjectivity in [the ten-gap exit register](https://github.com/eliottcassidy2000/math/blob/70777ece4d25873af7161ea3c9b4894a0674fe25/research/euclid-gilbreath-prime199-ten-gap-quotient-collisions.md) can be exponentially large, even with the endpoint pinned and even with the multiset of gaps supplied.

## Upper bound

Reducing the left register modulo two gives a triangular Pascal transform of the original word's parity vector, with diagonal ones. Thus each site bearing 2, the only even symbol, is determined. If there are t odd sites, the pinned span fixes the number of 3s exactly, so the fiber size is bounded by the central binomial coefficient at t.

If all sites are odd, write w=1+2u with u binary. After the first difference, all heights are twice the corresponding binary heights of u, and the initial w[0] itself fixes u[0]. Dividing the noninitial left register by 2 and adjoining u[0] gives the full left Pascal register of u, which is invertible. Hence this case is injective. Otherwise t<=n−1. For n>=3 equality needs t=n−1 and a central number of 3s. If the unique 2 is not first, the known initial left apex fixes one odd site, so the central family cannot all be present.

## Attainment and transport

Take w=(2,v), with v any {1,3} word of length n−1 containing exactly floor((n−1)/2) copies of 3. The first difference row begins with 1 and all later entries are 0 or 2. The same is true at every further level: subtracting 1 from either 0 or 2 in absolute value gives 1, and differences among 0 and 2 stay in {0,2}. Thus every word has L(w)=(2,1,...,1) and the same span. At n=3 the two words are (2,1,3) and (2,3,1); n=2 is injective.

Prepending one old driver x transforms the left register to u[0]=x and u[j+1]=|u[j]−L(w)[j]|. Hence no sequence of old drivers distinguishes two members of this fiber by that register. Pinning the left endpoint and multiplying every half-gap by an odd wheel product P places the entire fiber in one chosen nonzero residue class at each wheel prime and preserves indistinguishability. This scaling statement is about register fibers, **not** about preserving a bounded Gilbreath height or obtaining prime tapes.

## Small exact census

```js
function left(a){const n=a.length;let G=a.slice(),z=[G[0]];for(let j=1;j<n;j++){for(let i=0;i<n-j;i++)G[i]=Math.abs(G[i+1]-G[i]);z.push(G[0])}return z;}
function collapse(n,q){let H=new Map,M=new Map,A=Array(n).fill(1),bad=null,m=0;function go(j,sum){if(j===n){
 let l=left(A),v=l.join(","),k=sum+"|"+v;let a=H.get(k);
 if(!a)H.set(k,[A.slice()]);else {a.push(A.slice());if(!bad)bad=[sum,v,a];}
 return}
 for(let i=1;i<=q;i++){A[j]=i;go(j+1,sum+i)}
}go(0,0);let top=[];for(let [k,a] of H){if(a.length>m){m=a.length;top=[k,a]}};
 return {bad,m,top,states:H.size};
}
for(let n=2;n<=9;n++){
 let m=collapse(n,3).m,b=1;
 for(let j=1;j<=Math.floor((n-1)/2);j++)b=b*(n-j)/j;
 if(m!==b)throw Error("fiber "+n);
}
```
