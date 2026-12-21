# An averaged fifth moment gives 1,789 depth-six Moore ties

Assume the degree-57 diameter-two Moore graph exists. The [39-shore reparented tree](https://github.com/eliottcassidy2000/math/blob/b60a6e37fc9e1014f86e1c052f6be4d2984892ea/research/nemenyi-moore-39-shore-spectral-matching-1826-ties.md) can be built with at most **724 pins** rather than 761, giving **1,789 positive ties at depth six**, 59 above the lower bound. The gain is existential in the choice of 39 shores, not a claim for all choices.

## The full leaf graph has a known fifth moment

Root a breadth-first tree. On the 57×56 leaves each pair of branches is joined by a perfect matching, so the branch-constant sector has eigenvalues 56 and −1 with multiplicities 1 and 56. Its orthogonal complement consists of vectors summing to zero in each branch. Extending these by zero on the first layer and root gives an invariant ambient space: each first-layer vertex sees its own branch sum, which is zero. Hence this complement has only the ambient eigenvalues 7 and −8. Its dimension is 3,135 and trace zero, giving multiplicities 1,672 and 1,463. The full leaf adjacency has fifth trace
    56^5 − 56 + 1672·7^5 + 1463·(−8)^5 = 530893440.

A closed walk of length five in this triangle-free graph must be a five-cycle. Each five-cycle uses five distinct branches: two of its vertices in the same branch would have distance at most two on the cycle even though their only common neighbor in the full graph is their parent. For a uniformly selected set T of 39 branches, every five-cycle survives with probability (39)_5/(57)_5. After removing the branch-constant spectrum 38, (−1)^38, the expected fifth trace is therefore −330374850/53. The remaining traces in degrees 0 through 4 are the fixed values (2145,0,81510,−54834,4139226) computed in the earlier proof.

## A fifth-degree nonnegative pin certificate

On the branch-orthogonal space of any selected bank, all eigenvalues lie in [−8,7] by the ambient Rayleigh bounds: the vectors have total sum zero before and after zero extension. Take
    p(x) = (x+8)(500x²+698x−5736)² .
This is nonnegative on that interval. Its trace divided by p(7) bounds the multiplicity of 7. The mean of this ratio is exactly 26853994539346/37055115625, between 724 and 725. Thus some bank has at most 724 copies of 7 in that sector (the branch-constant sector contains none). The supported kernel of the −8 projector is contained in this 7-eigenspace, since the projector equation at the root gives total sum zero. Choosing coordinate pivots of that kernel uses at most 724 pins.

The [existing Hall bound and cut checks](https://github.com/eliottcassidy2000/math/blob/b60a6e37fc9e1014f86e1c052f6be4d2984892ea/research/nemenyi-moore-39-shore-spectral-matching-1826-ties.md) are uniform over the 39 selected branches and apply to at least 761 pins, hence apply to the selected bank here. The resulting tree has at most 3249−(2184−724)=1789 edges. The proof gives a search procedure on any candidate graph: evaluate the fifth-degree trace on banks and use any bank whose trace ratio is below 725.

No degree-57 graph is supplied, nor is the optimal 1,730 count at depth six proved.

## Exact arithmetic replay

```js
const fall=(x,k)=>{let a=1n;for(let i=0n;i<k;i++)a*=x-i;return a};
const d=38n,t=39n,n=t*56n,den=fall(57n,5n);
const whole=56n**5n-56n+1672n*7n**5n+1463n*(-8n)**5n;
const moments=[n,0n,n*d,0n,n*(2n*d*d-d)]
 .map((v,j)=>(v-d**BigInt(j)-(t-1n)*(-1n)**BigInt(j))*den);
moments.push(whole*fall(t,5n)-(d**5n-(t-1n))*den);
const a=-5736n,b=698n,c=500n,p7=15n*(a+7n*b+49n*c)**2n;
const coeff=[8n*a*a,a*a+16n*a*b,2n*a*b+8n*(b*b+2n*a*c),
              b*b+2n*a*c+16n*b*c,2n*b*c+8n*c*c,c*c];
const numerator=coeff.reduce((z,x,i)=>z+x*moments[i],0n);
if(whole!==530893440n || 53n*moments[5]!==-330374850n*den)throw Error("fifth trace");
if(numerator/(p7*den)!==724n)throw Error("pin ceiling");
```
