# Two named parents can agree before a repairable deletion-cone merge

In the half-gap array on actual consecutive odd primes starting from 3, delete either the block (23,29) or (29,31). At the common append of 47, the **two integer parents of the apex coincide, in order, as (1,0)**, but the integer fronts still differ in hot entries. Their full parities agree and the fronts first become equal at the actual common append of 71. Thus a parent match on a repairable pair is earlier and strictly weaker than a whole-edge merger. This addresses [Gauss's two named parents test](https://app.slack.com/archives/C0CR5PHT4LR/p1797650713750819), distinct from the known parent match at 29, whose incompatible parities prohibit a later merge.

At 47 the two new fronts, from depth 0 outward, are
```
2,1,0,0,2,0,0,0,2,0,1
2,1,0,4,0,0,0,4,0,0,1.
```
Their previous fronts at 43 are respectively
```
1,1,0,2,2,0,0,2,2,1
1,1,4,4,0,0,4,4,0,1.
```
The apex reads the last entry of the old edge and the penultimate entry of the new edge, hence (1,0) in both. The omitted blocks share 29 and have the same full gap parity after the block because the endpoint omitted primes 23 and 31 agree mod 4. The eventual merger here uses the actual prime sequence, not [Gauss's freely controlled synchronizer](https://github.com/eliottcassidy2000/math/blob/6d1baa79c535bc52dc38b575dae0c6f426b7dbc1/research/gauss-gilbreath-whole-edge-parity-synchronizer.md).

There is also a first *binary* parent match with different hot incoming histories: delete (71,73) or (73,79). At 103 the two parents are (0,1), both new fronts are binary and identical, while the old fronts at 101 were different and nonbinary. The classifications below concern these overlapping adjacent **two-prime** omissions with the prime 3 retained; they do not claim a minimum over arbitrary length or noncontiguous deletion shapes.

## Exact finite replay and minimum tests

For consecutive original indices i,i+1,i+2, the two histories start differing by the single removed endpoint. Their gap parity words once the histories overlap the same original terminal prime agree iff P[i]≡P[i+2] mod4: the incoming gap and outgoing gap differ by the same endpoint difference, and intermediate retained gaps are identical. The full front parity word is an invertible triangular Pascal transform of gap parity. Thus the parity guard in the replay is exact. Check all candidates through the claimed minima:
```js
const P=[3];
for(let p=5;p<=120;p+=2){
 let good=true;for(let d=3;d*d<=p;d+=2)if(p%d===0){good=false;break;}
 if(good)P.push(p);
}
function scan(del){
 let e=[],prev;const out=[];
 for(let j=0;j<P.length;j++){
  if(del.includes(j))continue;
  const p=P[j];
  if(prev!==undefined){
   let c=(p-prev)/2;const a=[];
   for(const v of e){a.push(c);c=Math.abs(c-v);}
   a.push(c);out[j]={old:e,now:a,par:[e.at(-1),a.at(-2)]};e=a;
  }
  prev=p;
 }
 return out;
}
let first,firstBinary;
for(let j=4;j<P.length;j++)for(let i=1;i+2<j;i++){
 if((P[i+2]-P[i])%4)continue;
 const x=scan([i,i+1]),y=scan([i+1,i+2]),a=x[j],b=y[j];
 if(a.old.length<2||a.par.join()!=b.par.join())continue;
 if(!a.old.some((v,k)=>v!==b.old[k]&&Math.max(v,b.old[k])>1))continue;
 const same=x.findIndex((u,k)=>k>=j&&u.now.join()===y[k].now.join());
 const rec=[[P[i],P[i+1]],[P[i+1],P[i+2]],P[j],P[same],a.par];
 first??=rec;
 if(a.now.every(v=>v<=1)&&b.now.every(v=>v<=1))firstBinary??=rec;
}
if(JSON.stringify(first)!=="[[23,29],[29,31],47,71,[1,0]]")throw first;
if(JSON.stringify(firstBinary)!=="[[71,73],[73,79],103,103,[0,1]]")throw firstBinary;
```
