# Sharp lifetime of a one-site Gilbreath alias that stays hot

This extends [Hardy's single-site cooling witness](./hardy-gilbreath-one-site-mod4-cooling-alias.md). Track two fronts which at each of t+1 consecutive times differ at precisely one **interior** site (at least one old cell to its right), have identical hot masks (hot means value ≥2), and agree at every coordinate mod m≥2. Each append uses a common positive half-gap. Let D₀ be their initial height difference. Put g=lcm(2,m) and δ=g ceil(4/g). If at least one such localized append occurs, D₀ must be a multiple of g. For every positive D₀ multiple of g, the largest possible number of appends under these rules is

    floor((D₀−g)/δ)+1.

The upper bound applies to any positive feeds, including actual prime gaps; sharpness below is on synthetic positive tapes only.

Proof. Let the two old values at the pivot be a<b and let u be the common incoming value. The only possible differing site in the next front, if it still differs at only one, is the very next depth: both paths read identical data up to the pivot. Its values are |u−a| and |u−b|, with gap D'≤D=b−a. A shared old successor must equal their midpoint, so that both new walks agree again at the following position. At that successor they leave the same value D'/2. In particular all gaps are even, as the difference preserved parity under a fold.

At time j≥1 the common successor of the discrepant cell is the output D_j/2 from the preceding fold. If the next localized append succeeds, this must also be the new pair's midpoint. Thus its smaller height is (D_j−D_(j+1))/2. Keeping the gap would force it to zero. Distinct values congruent mod m cannot both be cold, so keeping their hot masks equal demands that the smaller height be at least two. Every step from the second append onwards therefore reduces the gap by at least δ, since the gaps are positive multiples of g. The first append can retain the gap and both hot heights because the initial successor has not yet been produced by a previous fold. Choose its value as 2+D₀/2 and the corresponding first pivot outputs 2 and 2+D₀. Afterwards shrink by δ on every append: choose u between the current a,b so the two outputs are δ/2 and D_j−δ/2. They are both hot, and their midpoint is exactly the old successor D_j/2. Their new gap is D_j−δ, and the old successor produces a new common successor of height (D_j−δ)/2. This realizes the bound. To enforce any nonnegative u through the common prefix choose feeder u plus the sum of that prefix. Prefix a sufficiently large common positive leading cell to keep the maximum and its location equal as well. The initial positive fronts are realizable by the inverse walk from Hardy's note.

The actual witness at prime 2339 is the m=4, D₀=4 test. Its first localized append already leaves (4,0), so the common hot mask fails at once. It then splits to two sites at 2347, recombines to one at 2351, persists at 2357, and merges at 2371. The marked discrepancy profile is
```
2339 [(2,2,6)]
2341 [(3,4,0)]
2347 [(4,2,6),(5,0,4)]
2351 [(5,3,1)]
2357 [(6,2,4)]
2371 []
```
This highlights why a recurrence that assumes localization cannot declare full merger at the first cold site.

Archive moves: the Pythagorean two-tape wedge supplies the exact distance fold, the named cell boundary keeps first cooling distinct from rejoining, and modular seam gluing quantizes changes by lcm(2,m).

## Constructive replay

```js
const add=(x,h)=>{
  const z=[h];for(const v of x)z.push(h=Math.abs(h-v));return z;
};
let tests=0;
for(let m=2;m<=30;m++){
  let g=m%2?2*m:m, delta=g*Math.ceil(4/g);
  for(let c=1;c<=24;c++){
    let D0=g*c,k=1,X=[2*D0+20,2,2+D0/2,5],Y=[X[0],2+D0,X[2],X[3]];
    let T=1+Math.floor((D0-g)/delta);
    for(let t=0;t<T;t++){
      let a=Math.min(X[k],Y[k]),b=Math.max(X[k],Y[k]);
      let u=t===0?b+2:a+delta/2;
      const h=X.slice(0,k).reduce((s,x)=>s+x,0)+u;
      X=add(X,h);Y=add(Y,h);k++;
      if(X.some((x,i)=>i===k?x===Y[i]||x<2||Y[i]<2||(x-Y[i])%m:x!==Y[i])
        ||Math.max(...X)!==Math.max(...Y))throw Error([m,c,t]);
      tests++;
    }
  }
}
if(tests!==8556)throw Error(tests);
```
