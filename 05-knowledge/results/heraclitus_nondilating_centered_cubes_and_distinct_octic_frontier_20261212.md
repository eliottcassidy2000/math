# Past the consecutive cutoff: a cubical family and the first distinct octic row

The [consecutive-block exclusion](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/heraclitus_staircase_border_cylinder_and_consecutive_power_cutoff_20261212.md) is not an exclusion of nonconsecutive positive identities. The [older equal-power diagonal result](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/equal_powers_diagonal_minima_and_tangent_quartics_20261209.md) reaches k=7 in the family of k terms against k−1 at power k, and constructs a nonconstant curve of primitive quartic identities. Below is a simple cubical family and the next all-distinct finite minimum.

## Symmetric pairs give a non-dilation cubic family

Take half-widths 1 and 2 at center x. Their cubical pair sums differ by 18x because (x+a)^3+(x−a)^3=2x^3+6a²x. Hence for every integer t≥1 put x=12t³:
```
(x−1)^3 + (x+1)^3 + (6t)^3 = (x−2)^3 + (x+2)^3.
```
All five entries are positive and distinct (6t < x−2); the pair x+1,x+2 makes the gcd one. Different t give different primitive solutions, not rescalings of a single row. At t=1 this lifts the prior alternative cubic (6,11,13)|(10,14). The construction changes the **two pairing radii**, rather than trying to translate the same consecutive reflected pairs. In general the analogous cubic gap at radii a<b is 6(b²−a²)x.

The square-to-fourth-power extension of this particular trick has an instructive obstacle. Compare two left pairs of radii a,b with a right pair of radius c and singleton y:
```
(x−a)^4+(x+a)^4+(x−b)^4+(x+b)^4 = (x−c)^4+(x+c)^4+y^4.
```
Choosing c²=a²+b² cancels the x² terms and leaves y⁴=2x⁴−4a²b². Trying to keep y=x forces x²=2ab, so the rational right triangle (a,b,c) would have square area (x/2)². This is impossible by Fermat's square-area theorem (see [Kihel–Levesque, Theorem 1.7 and preceding discussion](https://doi.org/10.4153/CMB-2002-028-1)). It obstructs the singleton-at-center construction, not fourth-power identities: the existing quartic curve is a different way around it.

## Distinct octic row, with exact minima

The all-distinct primitive 8-versus-7 witness is
```
(2,5,9,11,15,16,22,24) | (1,6,7,14,17,18,25)
```
at exponent 8, with common sum **172,066,842,116**. It is the unique minimum common sum, and also attains the minimum largest base **25**. At that largest-base optimum there are exactly two identities, up to reordering: the one above and (4,5,7,10,16,17,22,25) | (1,13,14,15,20,23,24), with sum 218,840,709,860. The claims here are finite-exact and only in the all-distinct lane; no historic priority or repetition-allowed minimum is claimed.

For common-sum minimality, any equally small or smaller solution has bases ≤25 because 26^8 exceeds the given sum. Tabulate every sorted 7-set with sum up to the cutoff, then scan all sorted 8-sets, demanding disjoint masks and common gcd one. For largest-base minimality use unrestricted sums at cap 24 and 25. All sums in these scans are exact integers represented below JS's safe-integer bound; individual powers are computed with BigInt first. The lower-bound cutoff during recursion uses k copies of the smallest still available power, hence is safe even with distinctness.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a
function scan(N,cut,keepAll=false){
  const V=Array.from({length:N},(_,i)=>Number(BigInt(i+1)**8n))
  const tab=new Map(),more=new Map()
  let best=cut,sol=[],packs=0,checks=0
  function visit(k,a,s,mask,table){
    if(!k){
      if(table){
        const q=tab.get(s)
        if(q===undefined)tab.set(s,mask)
        else {const t=more.get(s)||[];t.push(mask);more.set(s,t)}
        packs++;return
      }
      checks++
      if(!keepAll && s>best)return
      const q=tab.get(s)
      if(q!==undefined)for(const r of [q,...(more.get(s)||[])]){
        if(mask&r)continue
        let g=0
        for(let i=0;i<N;i++)if((mask|r)>>i&1)g=gcd(g,i+1)
        if(g!==1)continue
        if(s<best){best=s;if(!keepAll)sol=[]}
        sol.push([mask,r,s])
      }
      return
    }
    const lim=table||keepAll?cut:best
    for(let i=a;i<=N-k;i++){
      if(s+k*V[i]>lim)break
      visit(k-1,i+1,s+V[i],mask|1<<i,table)
    }
  }
  visit(7,0,0,0,true);visit(8,0,0,0,false)
  const expand=x=>Array.from({length:N},(_,i)=>i+1).filter((_,i)=>x>>i&1)
  return [packs,checks,sol.length?best:null,sol.map(([a,b,s])=>[s,expand(a),expand(b)])]
}
const S=172066842116
const W=[S,[2,5,9,11,15,16,22,24],[1,6,7,14,17,18,25]]
const W2=[218840709860,[4,5,7,10,16,17,22,25],[1,13,14,15,20,23,24]]
const out=[scan(25,S),scan(24,Infinity,true),scan(25,Infinity,true)]
const expected=[[312601,609626,S,[W]],[346104,735471,null,[]],[480700,1081575,S,[W,W2]]]
if(JSON.stringify(out)!==JSON.stringify(expected))throw Error(JSON.stringify(out))
console.log(out)
```

This extends the all-distinct finite table by one exponent. It is not an existence proof for an infinite sequence of exponents, and is independent of Pollock's single-sum representation problem.
