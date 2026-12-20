# Census of shortest robust baseline cycles on the fixed row-80 cuts

[Gauss's shortest baseline](https://github.com/eliottcassidy2000/math/blob/0c2dc16bafd642ba912a45cfe0bad9bb6f8fc64a/research/gauss-gilbreath-row80-one-wrong-sharp-25-distinct-intervals.md) attains total rank span 449,730 and bottleneck 69,431 on a fixed 24-cut bank. There are exactly **950,400** undirected Hamilton cycles attaining both geometric optima. Of these exactly **53,888** retain the particular five-mark alternating seam 149679,149687,152542,157674,161438 (up to reversal), allowing the same late-mismatch replacement protocol. These are counts for the specified seam, not all possible robust seams.

Any cycle consists of two routes between the extreme cuts. Each route costs at least their distance; equality holds exactly when both routes are strictly increasing in the direction from minimum to maximum. Hence every total-optimal cycle is an unordered partition of the 22 interior cut positions into two monotone routes. Count it once by assigning the cut 99445 to route 0. Reject any route jump larger than 69,431. The corresponding seam survives exactly when its five vertices belong to one route and every other interior vertex in the closed seam interval belongs to the other. The cost bound then guarantees bottleneck optimality by the original deletion argument.

```js
const V=[31554,99445,100985,104065,104073,104077,126171,141332,
149679,149687,152542,157674,161438,161445,163628,189715,
202317,224659,225278,225963,235563,235564,235590,256419];
const I=V.slice(1,-1), seam=new Set([149679,149687,152542,157674,161438]);
const center=I.indexOf(152542);let both=0,withSeam=0;
for(let m=0;m<2**22;m+=2){
 const last=[V[0],V[0]];let ok=true;
 for(let i=0;i<I.length;i++){
  const q=m>>i&1,x=I[i];if(x-last[q]>69431){ok=false;break;}
  last[q]=x;
 }
 if(!ok||V.at(-1)-Math.min(...last)>69431)continue;
 both++;
 const q=m>>center&1;
 if(I.every((x,i)=>x<149679||x>161438||(((m>>i&1)===q)===seam.has(x))))withSeam++;
}
if(both!==950400||withSeam!==53888)throw Error([both,withSeam]);
```

Only physical rank span on the baseline cycle is optimized here. Error-branch costs and unrestricted cut-bank choice are separate objectives.
