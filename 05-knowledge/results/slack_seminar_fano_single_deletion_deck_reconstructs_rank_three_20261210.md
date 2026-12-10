# One marked deletion reconstructs every three-dependency error configuration

The [nine-site collision](slack_seminar_hamming_puncture_first_cospectral_affine_pair_20261210.md) is repaired by its deletion deck. In fact this repair holds at **every error count** if the affine-dependency code has dimension three (codimension of the affine configuration in the affine simplex on its sites). It is enough to have the unmarked weight ledger and the multiset of ledgers after all one-site deletions. No labels or correspondence between deletion outcomes are needed. This is a finite certificate on the seven codeword types, independent of how many columns the code has.

## Reduction to censored line data

Let \(t\) be the number of errors and \(z\) the number of zero columns of a generator matrix of the dimension-three dependency code. Index nonzero codewords by nonzero \(v\in\mathbb F_2^3\), and denote their weights by \(w_v\). Think of the seven \(v\)'s as Fano points colored by their weight, with increasing weights giving increasing colors.

Deleting a site shortens its dependency code: one keeps exactly the dependencies vanishing at that site, then removes the zero coordinate. A site with nonzero generator column \(u\) yields the three nonzero words on the line \(L_u=u^\perp\). Their shortened weights are unchanged. Each site with zero column instead returns the original nonzero weight multiset. Thus \(z\) is known and the observed triples are precisely all line triples with positive multiplicity. To see this directly, let \(m_u\) be the number of columns of type \(u\). Counting nonzero words at a given column yields
\[
 \sum_{v\in L_u} w_v=2(t-z-m_u),\qquad
 m_u=t-z-\frac12\sum_{v\in L_u}w_v.
\]
Indeed, inside the two-dimensional subspace defining \(L_u\) any other nonzero column type evaluates nontrivially on two of the three nonzero words. The visible line triples have sum strictly below \(2(t-z)\); all others have sum exactly \(2(t-z)\). No line can have a larger sum. A visible triple's multiplicity in the *line* multiset is its deletion multiplicity divided by its known positive \(m_u\).

## Seven-point certificate

Among two inequivalent ordered-colorings of the Fano plane with the same point color multiset, there is always a triple \(X\) whose multiplicity differs in their line multisets and another triple \(Y\) occurring in one of the two planes that strictly dominates \(X\) coordinatewise after sorting. Thus \(X\) has a smaller weight sum than \(Y\). Because no line can exceed the cutoff, \(X\) must be visible. The observed line data differ, so no collision remains.

The certificate enumerates just seven places, quotienting by the 168 basis changes. It checks 357 orbits in 64 point-multiset groups, giving 1,637 within-group comparisons. There is no search over code lengths or over weight values. The dominance test uses color order alone, so applies to all possible spacings of the distinct weights. Once the coloring is known up to a Fano automorphism, the displayed formula reconstructs every column multiplicity up to that same action. This recovers the code up to coordinate permutation and therefore the original affine configuration.

The following self-contained JavaScript returns \(\{64,357,1637,0\}\) in the sense of group count, orbit count, pair count, and unresolved count.

```js
const verify=()=>{
const lines=[];for(let i=1;i<8;i++)for(let j=i+1;j<8;j++)if((i^j)>j)lines.push([i-1,j-1,(i^j)-1]);
const gl=[];for(let a=1;a<8;a++)for(let b=1;b<8;b++)if(b!==a)for(let c=1;c<8;c++)if(![a,b,a^b].includes(c))gl.push(Array.from({length:7},(_,j)=>j+1).map(i=>(((i&1)?a:0)^((i&2)?b:0)^((i&4)?c:0))-1));
let groups=new Map();
for(let d=1;d<=7;d++){let a=Array(7).fill(0);const go=(j,m)=>{if(j===7){if(m!==((1<<d)-1))return;for(let g of gl){if(g.some((v,i)=>a[v]!==a[i])){let i=g.findIndex((v,i)=>a[v]!==a[i]);if(a[g[i]]<a[i])return;}}
let sig=[...a].sort().join(""), A=groups.get(sig)||[];
A.push({a:[...a],lines:lines.map(l=>l.map(i=>a[i]).sort().join("")).sort()});groups.set(sig,A);return;}for(let x=0;x<d;x++){a[j]=x;go(j+1,m|1<<x);}};go(0,0);}
let pairs=0,unresolved=[],equiv=X=>X.join(".");for(let [sig,g] of groups)for(let i=0;i<g.length;i++)for(let j=0;j<i;j++){pairs++;
let a=g[i].lines,b=g[j].lines,l=[...new Set(a.concat(b))];const count=(a,v)=>a.filter(w=>w===v).length;
let diff=l.filter(v=>count(a,v)!==count(b,v)).sort();
let dom=(x,y)=>x!==y&&[0,1,2].every(i=>x[i]<=y[i]);
if(diff.some(x=>l.some(y=>dom(x,y))))continue;
unresolved.push({sig,x:g[i],y:g[j],diff});
}
return {groups:groups.size,orbits:[...groups.values()].reduce((s,x)=>s+x.length,0),pairs,unresolved};
};
const r=verify();
if(r.groups!==64 || r.orbits!==357 || r.pairs!==1637 || r.unresolved.length)throw Error(JSON.stringify(r));
console.log(r);
```

In the punctured-cube application all ledgers in this proof can instead be supplied as full channel resolvents (for (m>4t)), by the [squared-character moment transform](slack_seminar_hamming_puncture_high_root_affine_dependency_census_20261210.md). This gives a uniform one-deletion reconstruction theorem, not just a separation trick for the first pair.
