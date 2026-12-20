# Two weight-seven names and seven weight-nine names are impossible at 26 lanes

For five erasures, the [current minimum is 26 or 27](https://github.com/eliottcassidy2000/math/blob/3f37f797bdaa36b54cb6737c2b959d66901da010/research/elliptic-nine-cm-five-erasures-26-29-bch-bracket.md). At length 26 the named weights are 7, 8, 9: the residual requires at least 17 sites, and a weight-six row would be disjoint from all others and lead to the short residual obstruction. Write (a,b,c) for their multiplicities.

With a nine-row the outside QR residual is even, so every codeword's parity is its inner product with each nine-row ([quadratic seam](https://github.com/eliottcassidy2000/math/blob/8e1689b7c4a030a7fa5d951f765485d2e1440f28/research/gauss-elliptic-five-erasure-quadratic-seam.md)). In particular a seven meets every nine once; an eight meets a nine in zero or two; and two nines meet once or three times. Pairwise outside distance also caps the intersection of any seven with a seven or eight at one, and any two eights at two.

**Exclusion of (2,0,7).** Every seven meets each nine once and the other seven at most once. Thus a seven has at most eight incidences with other rows. The degree histogram must use 26 nonzero columns, total incidence 77, and at most 78 shared row-pair incidences. Integer enumeration gives exactly four histograms:
    
    (0,1,25), (0,2,23,1), (0,3,21,2), (1,0,24,1),

with entries beginning at load one. All four have at most three load-two columns and at most one private column. For each seven, if it has s singleton columns, it has at most 1+s columns of load at least three, since each nonsingleton costs at least one incident pair and each load-three-or-more costs at least two. Thus it occupies at least 6-2s load-two columns. Across the two sevens this demands at least ten such incidences, versus capacity six. Contradiction.

The replay below certifies the only histogram input. The bound on pair incidences is 36+2*C(7,2)=78.

```js
const out=[];
function go(d,n,s,p,A){
 if(!n){if(s===77)out.push(A);return;}
 if(d>9||s+n*d>77)return;
 for(let x=0;x<=n;x++){let q=p+x*d*(d-1)/2;if(q<=78)go(d+1,n-x,s+x*d,q,[...A,x]);}
}
go(1,26,0,0,[]);
if(JSON.stringify(out)!=="[[0,1,25],[0,2,23,1],[0,3,21,2],[1,0,24,1]]")throw Error(out);
```

This excludes one mixed profile; it does not establish the unrestricted 26-lane answer.
