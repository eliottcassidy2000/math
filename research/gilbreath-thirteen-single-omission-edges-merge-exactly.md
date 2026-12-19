# Thirteen different single-omission histories merge into the same integer edge

Use the usual half-gap right edge from 3, with a first-hot mark measured in the actual integers. A single omission is always distinguishable in parity from the unedited edge, by the [single-omission front](https://github.com/eliottcassidy2000/math/blob/f846eb8a0c98f877f844b080a17bbbdf349b3fb5/research/weil-gilbreath-single-omission-parity-front-never-rejoins.md). Two *different* one-omission histories can instead have identical parity and can later become exactly identical as integer states.

## Exact parity criterion

Delete one prime at each of two different positions in the same original prefix; compare the shortened edges at a common later endpoint. Their parities agree iff the two deleted primes belong to the same contiguous run of primes of one residue mod 4. Indeed, the parity update is triangular and invertible as a map from the newest-to-oldest half-gap bits to the same-length right edge. For example an old edge bit is the XOR of the two new neighboring bits. Half-gap bits in turn reconstruct the prime residues mod 4 from the common final prime. If deletion positions are i<j, the two resulting residue words differ only by comparing the original entries at k and k+1 for i≤k<j. These agree exactly for a monochromatic run. All later common appends retain the parity match.

## Exact integer merger criterion

Let a and a' be two edge states of the same length and let b be the new edge computed from a common half-gap g on state a. The updated states agree in the integers iff
```
2 b_i = a_i + a'_i   at every i with a_i != a'_i .
```
In fact equal outputs at coordinate i+1 with a common incoming height b_i mean |b_i−a_i|=|b_i−a'_i|, whose only nontrivial solution is the midpoint. This proves necessity and also sufficiency by induction from b_0=g. Once the full integer states agree, every later common continuation agrees, without a bound on its gaps. A set of more than two states can merge in one step only if at every coordinate there are at most two distinct old heights with that same midpoint rule.

Already the omissions 13 and 17 give edges (1,2,1,1,0) and (3,2,1,1,0) at 19. The actual next half-gap 2 is the midpoint, so the two integer edges merge at 23 into (2,1,1,0,1,1).

## Thirteen-way actual replay

Take the consecutive prime run
```
241603, 241639, 241643, 241651, 241663, 241667, 241679,
241687, 241691, 241711, 241727, 241739, 241771.
```
Each prime is 3 mod 4. Construct thirteen tapes, each omitting exactly one distinct member of the run and otherwise keeping the genuine primes. At their first common endpoint 241781 the thirteen integer edges are distinct but share their whole parity word. They merge, in order, as follows (the intermediate endpoints not listed have unchanged class count):
```
endpoint  241781 241783 241811 241847 241861 241867 241903 241919 242057 242069
classes       13     12     10      8      7      5      4      3      2      1
```
Every tested prefix of every tape through the merger keeps the half-gap apex binary. At 242069 every integer cell of the right edge is identical across the thirteen tapes. This does not say that the omitted tapes are consecutive-prime tapes; *they never merge in parity with the unedited edge*. It bounds what an edge read can remember about the identity of an omission, not the prime-2 wall at all heights.

## Independent exact replay

Use a sieve and direct absolute differences, with all prefix apices and the initial parity coincidence checked. No assumed finite cooling cutoff is used.

```js
const bad=new Uint8Array(260001),P=[];
for(let p=3;p<bad.length;p+=2)if(!bad[p]){
 P.push(p);for(let j=p*p;j<bad.length;j+=2*p)bad[j]=1;
}
function push(edge,n,g){if(g>65535)throw Error('word overflow');for(let i=0;i<n;i++){const x=edge[i];edge[i]=g;g=Math.abs(g-x);}edge[n]=g;return g;}
function eq(a,b,n){for(let i=0;i<n;i++)if(a[i]!==b[i])return false;return true;}
const k0=P.indexOf(241603), k1=P.indexOf(241771)+1;
const initial=new Uint16Array(P.length+1),genuine=new Uint16Array(P.length+1);
for(let k=1;k<k0;k++)if(push(initial,k-1,(P[k]-P[k-1])/2)>1)throw Error("baseline heat");
const list=[];
for(let d=k0;d<k1;d++){
 const a=initial.slice();let n=k0-1, prev=P[k0-1];
 for(let k=k0;k<=k1;k++)if(k!==d){if(push(a,n++,(P[k]-prev)/2)>1)throw Error("edit heat "+P[d]);prev=P[k];}
 list.push({d:P[d],a,n});
}
for(const v of list){
 if(v.d%4!==3||v.n!==list[0].n)throw Error('residue run');
 for(let k=0;k<v.n;k++)if((v.a[k]^list[0].a[k])&1)throw Error('parity');
}
let all=null,history=[],prev=0;
for(let k=k1;k<=k1+240;k++){
 if(k>k1)for(const v of list)if(push(v.a,v.n++,(P[k]-P[k-1])/2)>1)throw Error("edit heat later "+v.d);
 let classes=[];
 for(const v of list){const c=classes.find(g=>eq(g[0].a,v.a,v.n));if(c)c.push(v);else classes.push([v]);}
 if(classes.length!==prev){history.push([P[k],classes.length]);prev=classes.length;}
 if(classes.length===1){all=P[k];break;}
}
const wanted=[[241781,13],[241783,12],[241811,10],[241847,8],[241861,7],[241867,5],[241903,4],[241919,3],[242057,2],[242069,1]];
if(P[k1]!==241781||all!==242069||JSON.stringify(history)!==JSON.stringify(wanted))throw Error('wrong merger record');
```
