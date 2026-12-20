# One mismatched tree leaf gives a robust Gilbreath certificate

[Shannon's tree transport](https://github.com/eliottcassidy2000/math/blob/eee7d90da00116d73f93d093596f87790fedf74b/research/shannon-gilbreath-unordered-overlap-tree-rigidity-and-transport.md) bounds the difference of two apices. [Euler's overlapping-lag count](https://github.com/eliottcassidy2000/math/blob/74e12f9de90bf894701f556be276ec36f185efee/research/euler-gilbreath-overlap-zero-count-by-lag.md) prices structural zero. There is a useful next threshold, **transport one**, which allows the original gap *magnitudes* to remain unknown in a named pattern.

Suppose two comparison trees have a matching with one discrepant leaf, carrying labels b,c. Changing the numeric value of each label consistently gives transport at most |b−c|, whatever the other magnitudes. For integral values with |b−c|=1 the scalar difference is exactly one: modulo 2 either scalar is the sum of its leaves, and the named matching shows the sums differ by one modulo 2. This is a multi-mark certificate, not a statement that independent occurrences of the same gap may vary independently.

## Exact transport for every periodic three-letter register

Let the three starting phases come from a cyclic word xyz of arbitrary numeric labels. Any two distinct phases have child sets that share one phase. Match that whole subtree to itself and recurse on the two unmatched phases. Therefore any depth of unfolding leaves at most one discrepant leaf. For the neighboring length-n windows starting at phases x and y, the ordered pair of unmatched leaf labels cycles through

    (x,y), (x,z), (y,z), (y,x), (z,x), (z,y)

as n runs from 1 through 6, then repeats. The transport cost is **exactly** the absolute difference of this pair: the exhibited matching gives the upper bound, and the difference of the sums of all numerical leaves gives the same lower bound by the triangle inequality. Rotating the original phases permutes the labels in this statement. In particular the seven-gap word (x,y,z,x,y,z,x) has depth-six apex exactly one whenever |y−z|=1 and the labels are integral, with no cap on x or on the shared shift of y,z.

The numerical period-three row also has a separate Euclidean structure. After one step its unordered magnitudes are u,v,u+v for u,v the two adjacent separations in the original sorted triple. Each further step replaces the unordered pair u,v by |u−v|, min(u,v). On integers this hits (0,g,g) up to rotation, where g=gcd(u,v), after exactly the sum of the subtractive Euclidean quotients beyond the first step (or immediately if u or v was zero). The named transport and the numerical Euclidean reduction retain different information: the former keeps the protected pair at every depth; the latter gives the eventual three-cycle regardless of the phase labels.

## A prime-side test beyond the reflection roof

On actual consecutive odd primes through 20,000,000, the clipped transport bank finds 685 depth-six certificates with cost one. Of those, 11 are non-reflection examples and all eleven have the period-three form above, starting at 58,711, 125,669, 1,601,443, 2,476,303, 2,921,173, 4,943,053, 5,498,413, 8,179,607, 11,917,747, 16,044,689 and 17,601,767. Example: the window **58,711–58,787** has half gaps (8,3,4,8,3,4,8). At depth seven two of seven certificates are non-reflection: the periodic word (3,2,7,3,2,7,3,2) starting at 18,224,023, and the framed alternating word (6,4,5,4,5,4,5,6) starting at 3,979,181. In the latter replace the three distinct magnitudes by x,y,z respectively with |y−z|=1; the single-defect matching still works. At depths 8 through 12, this scan finds no unit transport beyond the reflection screen.

The integer clip at 2 is exact at the decision boundary: min and addition commute with saturation at 2 in the requisite sense, so no calculation below 2 is changed by storing only 0,1,2. Run the bank at initially sufficient lags, then lower the largest lag by one per layer. This extends the marked reflection screen, not the actual prime-2 wall. Its mechanisms are a three-phase overlap register, a single XOR leaf discrepancy, and a subtractive Euclidean renewal.

## Exact prime replay

```js
console.log((()=>{let N=20_000_000,H=13;const F=new Uint8Array(N+1);
for(let a=3;a*a<=N;a+=2)if(!F[a])for(let b=a*a;b<=N;b+=2*a)F[b]=1;const P=[];for(let n=3;n<=N;n+=2)if(!F[n])P.push(n);
const G=P.slice(1).map((x,i)=>(x-P[i])/2),L=G.length;
let old=Array.from({length:H},(_,k)=>{const a=new Uint8Array(L-k);for(let i=0;i+k<L;i++)a[i]=Math.min(2,Math.abs(G[i]-G[i+k]));return a;});
let out=[];function roof1(i,d){if(Math.abs(G[i]-G[i+d])!==1)return false;for(let j=1;j<(d+1)/2;j++)if(G[i+j]!==G[i+d-j])return false;return true;}
for(let d=1;d<=H;d++){
 const A=old[1];let a=0,b=0, w=[];
 for(let i=0;i<A.length;i++)if(A[i]===1){a++;if(!roof1(i,d)){b++;if(w.length<4||d>=6)w.push([P[i],P[i+d+1],G.slice(i,i+d+1)])}}
 out.push({d,count:a,other:b,w});if(d+1>=H)break;
 const next=[new Uint8Array(L-d)];
 for(let k=1;k<old.length-1;k++){const q=new Uint8Array(L-d-k);const t=old[k],u=old[k+1],z=old[k-1];for(let i=0;i<q.length;i++)q[i]=Math.min(2,t[i]+t[i+1],u[i]+z[i+1]);next.push(q);}
 old=next;
}return out;
})());
```
