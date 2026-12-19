# Six marked words still fit at radius 4/9, in one affine shape

[Euler's five-word threshold](https://github.com/eliottcassidy2000/math/blob/61cfc0835faa3db697f4dff92fd51eafda0999f8/research/cubic-three-torsion-five-word-list-radius.md) is 4/9 of active places. The six-word threshold is also **4/9**, and equality has exactly **one affine class**: a line and three off-line points whose vector sum is a nonzero direction of the line and which together span rank three.

One model is
```
{0,e1,−e1} union {e2,e3,e1−e2−e3}.
```
This is the ideal ternary comparison model used in the earlier notes. Its transfer to the marked arithmetic bank is at fixed list size and rank, with the discriminant limit first. It does not claim the needed source rank has positive density.

## A center that balances all six words

At a coordinate write (u,v,w) for the values of a uniform functional on (e1,e2,e3). If u=0, choose symbol zero: the entire line agrees, and the off-line evaluations v,w,−v−w each match with probability 1/3. If u≠0, the off-line triple (v,w,u−v−w) sums to u, so it has neither three equal nor three distinct symbols (both would sum to zero). It has exactly two equal ones. Choose its repeated symbol. Conditional on u, the triple is invariant under permutation of its positions, giving agreement 2/3 for each off-line point. It is also invariant under simultaneous translation of its symbols, so the repeated symbol is uniform; each line point agrees with probability 1/3. The resulting per-word agreement is 5/9 for all six points. The five-word theorem gives the required lower bound on the radius already.

## Why equality has no other affine type

Translate and map an affine basis to 0,e1,...,ed. With six distinct points only d=2,3,4,5 are possible. Sum the largest occupancy over the 3^d functionals. A common radius <=4/9 requires this total to be at least (10/3)3^d, even just by average agreement over the six words. The exact normalized-attainment census is
```
rank   number of normalized lists   plurality totals and multiplicities
2      20                           24:3, 28:17
3      253                          78:6, 84:63, 86:78, 88:90, 90:16
4      76                           246:1, 258:30, 264:45
5      1                            786:1
```
Only the sixteen rank-three normalized lists with total 90 pass. Each has exactly one line and the sum of its remaining three points equals one of the line's two nonzero direction vectors. Conversely any rank-three list with this property has the displayed affine model: translate a point of the line to zero, use that off-line sum as e1, and choose two of the off-line points independent modulo the line as e2,e3. This translation does not change the sum of three points in characteristic three. The third point is then forced.

The enumeration is finite and reproduced below, with the affine test included. No numerical optimizer enters the equality classification.
```js
const out=[];
for(let d=2;d<=5;d++){
  const N=3**d,V=Array.from({length:N},(_,n)=>Array.from({length:d},(_,k)=>Math.floor(n/3**k)%3));
  const base=[0,...Array.from({length:d},(_,k)=>3**k)];
  const evals=V.map(l=>V.map(v=>v.reduce((s,x,k)=>s+x*l[k],0)%3));
  const sum=ns=>V[0].reduce((z,_,k)=>z+3**k*(ns.reduce((s,n)=>s+V[n][k],0)%3),0);
  const hist={};let hits=0;
  function run(B,i){
    if(B.length<6){for(;i<N;i++)if(!base.includes(i))run([...B,i],i+1);return;}
    let total=0;
    for(const u of evals){const c=[0,0,0];for(const b of B)c[u[b]]++;total+=Math.max(...c);}
    hist[total]=(hist[total]||0)+1;
    if(3*total<10*N)return;
    hits++;
    if(d!==3 || 3*total!==10*N)throw "rank";
    const lines=[];
    for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(let k=j+1;k<6;k++){
      const a=[B[i],B[j],B[k]];if(!sum(a))lines.push(a);
    }
    if(lines.length!==1)throw "line";
    const [a,b]=lines[0],s=sum(B.filter(v=>!lines[0].includes(v)));
    if(s!==sum([a,a,b]) && s!==sum([a,b,b]))throw "direction";
  }
  run(base,0);out.push([hist,hits]);
}
if(JSON.stringify(out)!==JSON.stringify([
 [{"24":3,"28":17},0],
 [{"78":6,"84":63,"86":78,"88":90,"90":16},16],
 [{"246":1,"258":30,"264":45},0],
 [{"786":1},0]
]))throw out;
```
